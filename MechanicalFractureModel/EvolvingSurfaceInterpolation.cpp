#include <mpi.h>

#include "hl_ElementLocator.h"
#include "hl_MpiHelpers.h"

#include "EvolvingSurfaceInterpolation.h"
#include "Utils.h"

hiperlife::SmartPtr<hiperlife::DOFsHandler> CreateInitialProblemFromTimeFile(
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr,
        hiperlife::SmartPtr<InterpolationStruct>& interpolationStr)
{
    using namespace hiperlife;

    if(VerboseRank() and paramStr->getBoolParameter(Params::outputDebug))
        std::cout << "Using time file: " << paramStr->getStringParameter(Params::timeFile) << std::endl;

    if(!std::filesystem::exists(paramStr->getStringParameter(Params::timeFile))) {
        if (VerboseRank()) {
            std::cerr << "File " + paramStr->getStringParameter(Params::timeFile) + " does not exist" << std::endl;
            hiperlife::Finalize();
            exit(1);
        }
    }

    interpolationStr = Create<InterpolationStruct>();
    interpolationStr->setTemporalFiles(paramStr);

    const std::string fileReference = interpolationStr->getCurrentFile0();

    SmartPtr<MeshLoaderFields> meshLoaderRef = interpolationStr->getCurrentMeshLoader0();

    double scale = 0.0;
    if (paramStr->getRealParameter(Params::defMeshScale) < 0.0)
    {
        scale = ScaleMesh(meshLoaderRef);
    }
    else
    {
        scale = paramStr->getRealParameter(Params::defMeshScale);
        meshLoaderRef->scale(scale);
    }

    interpolationStr->scaleMesh = scale;
    if (VerboseRank() and paramStr->getBoolParameter(Params::outputDebug))
        std::cout << "Scaling mesh: " << interpolationStr->scaleMesh << std::endl;

    SmartPtr<DistributedMesh> mesh = Create<DistributedMesh>();
    mesh->setMesh(meshLoaderRef);
    mesh->setBalanceMesh(true);
    mesh->setGenerateCreases(true);
    mesh->setElementLocatorEngine(ElementLocatorEngine::BoundingVolumeHierarchy);
    mesh->Update();
    mesh->printFileLegacyVtk(paramStr->getStringParameter(Params::prefix) + "_mesh_loaded.vtk");

    interpolationStr->mapSimMeshNewToOld.resize(mesh->nPts());
    for (int i = 0; i < mesh->nPts(); i++)
        interpolationStr->mapSimMeshNewToOld[i] = mesh->_nodeBalMap->getOldIndex(i);

    SmartPtr<DOFsHandler> dofHand = Create<DOFsHandler>(mesh);
    dofHand->setNameTag("dofHandS");
    dofHand->setDOFs({"Ux", "Uy", "Uz", "d"});
    dofHand->setNodeAuxF({ "xR", "yR", "zR", "dmin", "Vtx", "Vty", "Vtz", "endUtx", "endUty", "endUtz", "Nx", "Ny", "Nz"});
    dofHand->Update();

    if(VerboseRank() and paramStr->getBoolParameter(Params::outputDebug)) {
        cout << "Number of elements: " << mesh->loc_nElem() << " / " << mesh->nElem() << endl;
        cout << "Number of nodes: " << mesh->loc_nPts() << " / " << mesh->nPts() << endl;
    }

    return dofHand;
}

void setDeformationFromTimeData(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand,
                                    hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr,
                                    hiperlife::SmartPtr<InterpolationStruct> interpolationStr,
                                    double time)
{
    using namespace hiperlife;
    interpolationStr->setCurrentTime(time);

    std::vector<double> locCoordsN0(dofHand->mesh->loc_nPts()*3);
    std::vector<int> locCreasesN0;
    std::vector<double> locCoordsCreasesN0;
    for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
        locCoordsN0[i*3 + 0] = dofHand->nodeAuxF->getValue("xR", i, IndexType::Local)
                               + dofHand->nodeDOFs->getValue("Ux", i, IndexType::Local);
        locCoordsN0[i*3 + 1] = dofHand->nodeAuxF->getValue("yR", i, IndexType::Local)
                               + dofHand->nodeDOFs->getValue("Uy", i, IndexType::Local);
        locCoordsN0[i*3 + 2] = dofHand->nodeAuxF->getValue("zR", i, IndexType::Local)
                               + dofHand->nodeDOFs->getValue("Uz", i, IndexType::Local);
        if (dofHand->mesh->nodeCrease(i, IndexType::Local) > 0) {
            locCreasesN0.push_back(dofHand->mesh->globalNodeId(i));
            locCoordsCreasesN0.insert(locCoordsCreasesN0.end(), {locCoordsN0[i*3 + 0], locCoordsN0[i*3 + 1], locCoordsN0[i*3 + 2]});
        }
    }

    vector<double> coordsN0 = hiperlife::MpiHelpers::allgatherv(locCoordsN0, hiperlife::NumProcs(), hiperlife::MyRank());
    vector<double> creasesCoordsN0 = hiperlife::MpiHelpers::allgatherv(locCoordsCreasesN0, hiperlife::NumProcs(), hiperlife::MyRank());
    vector<int> creasesN0 = hiperlife::MpiHelpers::allgatherv(locCreasesN0, hiperlife::NumProcs(), hiperlife::MyRank());

    vector<vector<double>> coordsN0_odd(dofHand->mesh->nPts(), vector<double>(3));
    for (int i = 0; i < dofHand->mesh->nPts(); i++) {
        coordsN0_odd[i][0] = coordsN0[i*3 + 0];
        coordsN0_odd[i][1] = coordsN0[i*3 + 1];
        coordsN0_odd[i][2] = coordsN0[i*3 + 2];
    }
    vector<vector<double>> interpolVelocities = interpolationStr->currDofh->interpolateDOFs(vector<int>({0, 1, 2}), coordsN0_odd);

    vector<vector<double>> creasesCoordsN0_odd(creasesN0.size(), vector<double>(3));
    for (int i = 0; i < creasesN0.size(); i++) {
        creasesCoordsN0_odd[i][0] = creasesCoordsN0[i*3 + 0];
        creasesCoordsN0_odd[i][1] = creasesCoordsN0[i*3 + 1];
        creasesCoordsN0_odd[i][2] = creasesCoordsN0[i*3 + 2];
    }
    vector<vector<double>> interpolDisplCreases = interpolationStr->currDofh->interpolateAuxF(vector<int>({3, 4, 5}), coordsN0_odd);

    for(int i = 0; i < dofHand->mesh->loc_nPts(); i++)
    {
        const int glIdx = dofHand->mesh->globalNodeId(i);

        const double dt = paramStr->getRealParameter(Params::deltaT);

        const double Vx = interpolVelocities[glIdx][0];
        const double Vy = interpolVelocities[glIdx][1];
        const double Vz = interpolVelocities[glIdx][2];

        dofHand->nodeAuxF->setValue("Vtx", i, IndexType::Local, Vx*dt);
        dofHand->nodeAuxF->setValue("Vty", i, IndexType::Local, Vy*dt);
        dofHand->nodeAuxF->setValue("Vtz", i, IndexType::Local, Vz*dt);

        const double Uxt = interpolDisplCreases[glIdx][0];
        const double Uyt = interpolDisplCreases[glIdx][1];
        const double Uzt = interpolDisplCreases[glIdx][2];

        dofHand->nodeAuxF->setValue("endUtx", i, IndexType::Local, Uxt);
        dofHand->nodeAuxF->setValue("endUty", i, IndexType::Local, Uyt);
        dofHand->nodeAuxF->setValue("endUtz", i, IndexType::Local, Uzt);

        if (dofHand->mesh->nodeCrease(i, IndexType::Local) > 0) {
            dofHand->nodeDOFs->setValue("Ux", i, IndexType::Local, Uxt);
            dofHand->nodeDOFs->setValue("Uy", i, IndexType::Local, Uyt);
            dofHand->nodeDOFs->setValue("Uz", i, IndexType::Local, Uzt);
            dofHand->setConstraint("Ux", i, IndexType::Local, 0.0);
            dofHand->setConstraint("Uy", i, IndexType::Local, 0.0);
            dofHand->setConstraint("Uz", i, IndexType::Local, 0.0);
        }
    }

    dofHand->UpdateGhosts();
    dofHand->nodeAuxF->UpdateGhosts();
}

static std::vector<char> serialize(vector<string> &v) {
    unsigned int total_count = 0;
    for (int i = 0; i < v.size(); i++ )
        total_count += v[i].length() + 1;

    std::vector<char> buffer(total_count);
    int idx = 0;
    for (int i = 0; i < v.size(); i++ ) {
        string s = v[i];
        for (int j = 0; j < s.size(); j ++ ) {
            buffer[idx++] = s[j];
        }
        buffer[idx++] = '*';
    }

    return buffer;
}

static std::vector<std::string> deserialize(std::vector<char>& buffer) {
    std::vector<std::string> restore;
    for(int i = 0; i < buffer.size(); i++ ) {
        const char *begin = &buffer[i];
        int size = 0;
        while(buffer[i] != '*') {
            size += 1; i++;
        }
        restore.push_back(string(begin, size));
    }
    return restore;
}

void InterpolationStruct::setTemporalFiles(hiperlife::SmartPtr<hiperlife::ParamStructure> params)
{
    paramStr = params;
    pressure_file = params->getStringParameter(Params::timeFile);
    pressure_path = std::filesystem::path(pressure_file).parent_path().string();
    max_time = params->getRealParameter(Params::maxTime);
    double frequency = params->getRealParameter(Params::frequency);

    if (hiperlife::VerboseRank()) {
        std::ifstream infile(pressure_file);

        if (!infile.is_open()) {
            std::cerr << "Error opening file: " << pressure_file << std::endl;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        std::string line;
        while (std::getline(infile, line)) {
            // Skip lines starting with '#'
            if (line.empty() || line[0] == '#') {
                continue;
            }

            std::istringstream iss(line);
            int step;
            std::string file;

            // Read the four columns
            if (!(iss >> step >> file)) {
                std::cerr << "Error reading line: " << line << std::endl;
                continue;
            }

            // Save the pressure and file into vectors
            p_files.push_back(file);
        }
        while (std::getline(infile, line)) {
            // Skip lines starting with '#'
            if (line.empty() || line[0] == '#') {
                continue;
            }

            std::istringstream iss(line);
            double step, pressure, dp;
            std::string file;

            // Read the four columns
            if (!(iss >> step >> pressure >> dp >> file)) {
                std::cerr << "Error reading line: " << line << std::endl;
                continue;
            }

            // Save the pressure and file into vectors
            p_files.push_back(file);
        }

        infile.close();

        // Check that pressure vector is sorted
        for (int i = 1; i < p_t.size(); i++) {
            if (p_t[i] < p_t[i - 1]) {
                std::cerr << "Pressure vector is not sorted" << std::endl;
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }

        // Check pressure file path and extensions:
        for (auto &p_file: p_files) {
            p_file = pressure_path + "/" + p_file;
            if (p_file.find('.') == std::string::npos) {
                p_file += ".vtm";
            }

            if (!std::filesystem::exists(p_file)) {
                std::cerr << "File " << p_file << " does not exist" << std::endl;
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }

        // Clean last pressure step:
        p_files.pop_back();

        // Fill time vector:
        time.resize(p_files.size());
        for (int i = 0; i < p_files.size(); i++)
            time[i] = 2.0 * M_PI * i / static_cast<double>(p_files.size()) / frequency;

        const double dt = time[1];
        double currTime = time.back() + dt;
        int currIndex = 0;
        while (currTime <= (max_time + dt)) {
            time.push_back(currTime);
            p_files.push_back(p_files[currIndex]);

            currTime += dt;
            currIndex = (currIndex + 1) % static_cast<int>(p_files.size());
        }

        assert(p_files.size() == time.size());

    }

    const int IdVerboseRank{0};

    // Broadcast the time/pressure values
    int vec_size = static_cast<int>(time.size());
    MPI_Bcast(&vec_size, 1, MPI_INT, IdVerboseRank, MPI_COMM_WORLD);
    time.resize(vec_size);
    MPI_Bcast(time.data(), vec_size, MPI_DOUBLE, IdVerboseRank, MPI_COMM_WORLD);

    // Broadcast the pressure files
    std::vector<char> buffer;
    if (hiperlife::VerboseRank())
        buffer = serialize(p_files);
    int buffer_size = static_cast<int>(buffer.size());
    MPI_Bcast(&buffer_size, 1, MPI_INT, IdVerboseRank, MPI_COMM_WORLD);
    buffer.resize(buffer_size);
    MPI_Bcast(&buffer[0], buffer_size, MPI_CHAR, IdVerboseRank, MPI_COMM_WORLD);
    if (!hiperlife::VerboseRank())
        p_files = deserialize(buffer);

    assert(p_files.size() == time.size());

    hiperlife::GlobalBarrier();

    // Initializing to cero
    setCurrentTime(0.0);

    // Print the pressure and file vectors
    if (hiperlife::VerboseRank() and paramStr->getBoolParameter(Params::outputDebug)) {
        for (int i = 0; i < time.size(); i++)
            std::cout << i << " " <<  time[i] << " " << p_files[i] << std::endl;
    }
}


void InterpolationStruct::setCurrentTime(double t)
{
    current_time = t;
    if(t > getTime0() and t < getTime1()) {
        LoadCurrentDofh();
        return;
    }

    // Find the two closest pressures
    int temp_idx0 = current_idx0 >= 0 ? current_idx0 : 0;
    int temp_idx1 = current_idx1 >= 0 ? current_idx1 : 0;
    for (int i = temp_idx0; i < p_t.size()-1; i++) {
        if (time[i] <= t) {
            temp_idx0 = i;
        }
        if (time[i+1] >= t) {
            temp_idx1 = i+1;
            break;
        }
    }

    if (temp_idx1-temp_idx0 != 1) {
        std::cerr << "Something weird happens in t: " << t << ". Final indices: " << temp_idx0 << ","
                  << temp_idx1 << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (temp_idx0 == -1 || temp_idx1 == -1) {
        std::cerr << "Time " << t << " is out of range" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (temp_idx0 == current_idx1) {
        current_idx0 = temp_idx0;
        meshLoader0 = meshLoader1;
        current_idx1 = temp_idx1;
        LoadNewMesh(current_idx1, meshLoader1);
    }
    else {
        current_idx0 = temp_idx0;
        LoadNewMesh(current_idx0, meshLoader0);
        current_idx1 = temp_idx1;
        LoadNewMesh(current_idx1, meshLoader1);
    }

    if (currDofh.is_null())
        CreateInitialDofh();
    else
        LoadCurrentDofh();
}

void InterpolationStruct::LoadNewMesh(int idx, hiperlife::SmartPtr<hiperlife::MeshLoaderFields>& meshLoader)
{
    using namespace hiperlife;
    meshLoader = Create<MeshLoaderFields>();
    meshLoader->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Lagrangian, 1);
    meshLoader->loadVtk(p_files[idx], MeshType::Sequential);
};

void InterpolationStruct::CreateInitialDofh()
{
    using namespace hiperlife;

    currMesh = Create<DistributedMesh>();
    currMesh->setMesh(meshLoader0);
    currMesh->setBalanceMesh(true);
    currMesh->setGenerateCreases(true);
    currMesh->setElementLocatorEngine(ElementLocatorEngine::Vtk);
    currMesh->Update();

    currDofh = Create<DOFsHandler>(currMesh);
    currDofh->setNameTag("dofHandS");
    currDofh->setDOFs({"Vx", "Vy", "Vz"});
    currDofh->setNodeAuxF({"xR", "yR", "zR", "Uxt", "Uyt", "Uzt", "UxA", "UyA", "UzA", "UxB", "UyB", "UzB", "xtN1", "ytN1", "ztN1"});
    currDofh->Update();

    mapPresMeshNewToOld.resize(currMesh->nPts());
    for (int i = 0; i < currMesh->nPts(); i++)
        mapPresMeshNewToOld[i] = currDofh->mesh->_nodeBalMap->getOldIndex(i);

    currDofh->nodeAuxF->setValue(0, 0, currDofh->mesh->_nodeData);
    currDofh->nodeAuxF->setValue(1, 1, currDofh->mesh->_nodeData);
    currDofh->nodeAuxF->setValue(2, 2, currDofh->mesh->_nodeData);

    LoadCurrentDofh();

    //currDofh->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_"+ "projection_" + std::to_string(paramStr->getIntParameter(Params::step)), true);
}

void InterpolationStruct::LoadCurrentDofh()
{
    double beatingAmplitude = paramStr->getRealParameter(Params::beatingAmplitude);

    currDofh->mesh->_nodeData->setValue(0, 0,currDofh->nodeAuxF);
    currDofh->mesh->_nodeData->setValue(1, 1, currDofh->nodeAuxF);
    currDofh->mesh->_nodeData->setValue(2, 2, currDofh->nodeAuxF);

    for (int i = 0; i < currDofh->mesh->loc_nPts(); i++) {
        const int glIdx = currDofh->mesh->globalNodeId(i);
        const int oldIdx = mapPresMeshNewToOld[glIdx];

        const double UxA = beatingAmplitude*meshLoader0->getDataFieldNode("Ux", oldIdx);
        const double UyA = beatingAmplitude*meshLoader0->getDataFieldNode("Uy", oldIdx);
        const double UzA = beatingAmplitude*meshLoader0->getDataFieldNode("Uz", oldIdx);
        const double UxB = beatingAmplitude*meshLoader1->getDataFieldNode("Ux", oldIdx);
        const double UyB = beatingAmplitude*meshLoader1->getDataFieldNode("Uy", oldIdx);
        const double UzB = beatingAmplitude*meshLoader1->getDataFieldNode("Uz", oldIdx);

        const double Ux_t = UxA + ((getCurrentTime() - getTime0()) / (getTime1() - getTime0())) * (UxB - UxA);
        const double Uy_t = UyA + ((getCurrentTime() - getTime0()) / (getTime1() - getTime0())) * (UyB - UyA);
        const double Uz_t = UzA + ((getCurrentTime() - getTime0()) / (getTime1() - getTime0())) * (UzB - UzA);

        currDofh->mesh->_nodeData->addValue(0, i, hiperlife::IndexType::Local, Ux_t);
        currDofh->mesh->_nodeData->scaleValue(0, i, hiperlife::IndexType::Local, scaleMesh);
        currDofh->mesh->_nodeData->addValue(1, i, hiperlife::IndexType::Local, Uy_t);
        currDofh->mesh->_nodeData->scaleValue(1, i, hiperlife::IndexType::Local, scaleMesh);
        currDofh->mesh->_nodeData->addValue(2, i, hiperlife::IndexType::Local, Uz_t);
        currDofh->mesh->_nodeData->scaleValue(2, i, hiperlife::IndexType::Local, scaleMesh);

        currDofh->nodeDOFs->setValue("Vx", i, hiperlife::IndexType::Local, scaleMesh*(UxB - UxA) / (getTime1() - getTime0()));
        currDofh->nodeDOFs->setValue("Vy", i, hiperlife::IndexType::Local, scaleMesh*(UyB - UyA) / (getTime1() - getTime0()));
        currDofh->nodeDOFs->setValue("Vz", i, hiperlife::IndexType::Local, scaleMesh*(UzB - UzA) / (getTime1() - getTime0()));

        currDofh->nodeAuxF->setValue("Uxt", i, hiperlife::IndexType::Local, Ux_t*scaleMesh);
        currDofh->nodeAuxF->setValue("Uyt", i, hiperlife::IndexType::Local, Uy_t*scaleMesh);
        currDofh->nodeAuxF->setValue("Uzt", i, hiperlife::IndexType::Local, Uz_t*scaleMesh);

        //if (paramStr->getBoolParameter(Params::output_debug))
        {
            currDofh->nodeAuxF->setValue("UxA", i, hiperlife::IndexType::Local, UxA);
            currDofh->nodeAuxF->setValue("UyA", i, hiperlife::IndexType::Local, UyA);
            currDofh->nodeAuxF->setValue("UzA", i, hiperlife::IndexType::Local, UzA);
            currDofh->nodeAuxF->setValue("UxB", i, hiperlife::IndexType::Local, UxB);
            currDofh->nodeAuxF->setValue("UyB", i, hiperlife::IndexType::Local, UyB);
            currDofh->nodeAuxF->setValue("UzB", i, hiperlife::IndexType::Local, UzB);
        }

    }

    currDofh->mesh->_nodeData->UpdateGhosts();

    currDofh->mesh->elementLocator()->setDistributedMesh(currDofh->mesh.getRawPtr());
    currDofh->mesh->elementLocator()->Update();

    currDofh->UpdateGhosts();
    const int step = paramStr->getIntParameter(Params::step);
    if (paramStr->getBoolParameter(Params::outputDebug))
        currDofh->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_"+ "projection_" + std::to_string(step), true);
}

void PenaltyInterpolationGaussPoints::GetGaussPointAtCurrentTime()
{
    const double time = _params->getRealParameter(Params::time);
    const int step = _params->getIntParameter(Params::step);
    const std::string prefix = _params->getStringParameter(Params::prefix) + "_" + to_string(step);
    _kPointsProc.resize(hiperlife::NumProcs());

    simGaussPtList = hiperlife::Create<hiperlife::ListKPoints>(_problemSimulation->getIntegrationPointList("Integ", 0));

    auto kPointsX = simGaussPtList->coordinates();
    int numKPoints = static_cast<int>(kPointsX.size()/3);
    MPI_Allgather(&numKPoints, 1, MPI_INT, _kPointsProc.data(), 1, MPI_INT, hiperlife::MpiComm());
    MPI_Exscan(&numKPoints, &_kPointsMyOffset, 1, MPI_INT, MPI_SUM, hiperlife::MpiComm());

    vector<double> coordsAll = hiperlife::MpiHelpers::allgatherv(kPointsX, hiperlife::NumProcs(),
                                                                 hiperlife::MyRank());

    vector<vector<double>> coordsAll_odd(coordsAll.size()/3, vector<double>(3));
    for (int i = 0; i < coordsAll.size()/3; i++) {
        coordsAll_odd[i][0] = coordsAll[i * 3 + 0];
        coordsAll_odd[i][1] = coordsAll[i * 3 + 1];
        coordsAll_odd[i][2] = coordsAll[i * 3 + 2];
    }

    hiperlife::timer::start("interpolation");
    auto interpDofh = _interpStruct->currDofh;
    xcppGaussPtList = interpDofh->mesh->closestPointProjection(coordsAll_odd);
    vtGaussVtList = interpDofh->interpolateDOFs(vector<int>({0, 1, 2}), coordsAll_odd);
    hiperlife::timer::stop("interpolation");
}

void PenaltyInterpolationGaussPoints::outputSimGaussPtList(const std::string& file) const
{
    if (hiperlife::VerboseRank()) {
        std::ofstream ofile(file);
        ofile << "e k x y z" <<  std::endl;
        ofile.close();
    }

    for (int p = 0; p < hiperlife::NumProcs(); p++)
    {
        if (p == hiperlife::MyRank())
        {
            std::ofstream ofile(file, std::ofstream::app);
            for (int e = 0; e < _dofHandSimulation->mesh->loc_nElem(); e++)
            {
                int glE = _dofHandSimulation->mesh->globalElemId(e);
                int numKPt = simGaussPtList->numKPoints(glE, hiperlife::IndexType::Global);
                for (int k = 0; k < numKPt; k++) {
                    auto orList = originalGaussPt(glE, k, hiperlife::IndexType::Global);
                    ofile << e << " " << k << " " << orList[0] << " " << orList[1] << " " << orList[2] <<  std::endl;
                }
            }
            ofile.close();
        }
        hiperlife::GlobalBarrier();
    }
}

void PenaltyInterpolationGaussPoints::outputXcppGaussPtList(const std::string& file) const
{
    if (hiperlife::VerboseRank()) {
        std::ofstream ofile(file);
        ofile << "e k x y z" <<  std::endl;
        ofile.close();
    }

    for (int p = 0; p < hiperlife::NumProcs(); p++)
    {
        if (p == hiperlife::MyRank())
        {
            std::ofstream ofile(file, std::ofstream::app);
            for (int e = 0; e < _dofHandSimulation->mesh->loc_nElem(); e++)
            {
                int glE = _dofHandSimulation->mesh->globalElemId(e);
                int numKPt = simGaussPtList->numKPoints(glE, hiperlife::IndexType::Global);
                for (int k = 0; k < numKPt; k++) {
                    auto clList = xcppGaussPt(glE, k);
                    ofile << e << " " << k << " " << clList[0] << " " << clList[1] << " " << clList[2] <<  std::endl;
                }
            }
            ofile.close();
        }
        hiperlife::GlobalBarrier();
    }
}
