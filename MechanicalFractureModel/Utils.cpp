#include "filesystem"

#include "hl_Parser.h"

#include "Physics.h"
#include "Utils.h"

using namespace hiperlife;

void outputTemporalEvolution(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand, hiperlife::SmartPtr<hiperlife::HiPerProblem> problem, hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr, int step, double time)
{
    double min_d = std::numeric_limits<double>::max();
    double max_d = std::numeric_limits<double>::min();
    double ave_d = 0.0;
    double min_dmin = std::numeric_limits<double>::max();
    double max_U = std::numeric_limits<double>::min();
    double max_V = std::numeric_limits<double>::min();
    double max_r = std::numeric_limits<double>::min();

    for(int i = 0; i < dofHand->mesh->loc_nPts(); i++)
    {
        const double d = dofHand->nodeDOFs->getValue("d",i,IndexType::Local);
        const double dmin = dofHand->nodeAuxF->getValue("dmin",i,IndexType::Local);
        const double Ux = dofHand->nodeDOFs->getValue("Ux",i,IndexType::Local);
        const double Uy = dofHand->nodeDOFs->getValue("Uy",i,IndexType::Local);
        const double Uz = dofHand->nodeDOFs->getValue("Uz",i,IndexType::Local);
        const double Vx = dofHand->nodeAuxF->getValue("Vtx",i,IndexType::Local);
        const double Vy = dofHand->nodeAuxF->getValue("Vty",i,IndexType::Local);
        const double Vz = dofHand->nodeAuxF->getValue("Vtz",i,IndexType::Local);
        const double x0 = dofHand->mesh->nodeCoord(i, 'x', IndexType::Local);
        const double y0 = dofHand->mesh->nodeCoord(i, 'y', IndexType::Local);
        const double r = std::sqrt((x0+Ux)*(x0+Ux) + (y0+Uy)*(y0+Uy));

        min_dmin = std::min(min_dmin,dmin);
        max_U = std::max(max_U, std::sqrt(Ux*Ux + Uy*Uy + Uz*Uz));
        max_V = std::max(max_V, std::sqrt(Vx*Vx + Vy*Vy + Vz*Vz));
        min_d = std::min(min_d, d);
        max_d = std::max(max_d, d);
        ave_d += d;
        max_r = std::max(max_r, r);
    }

    MPI_Allreduce(&min_d, &min_d, 1, MPI_DOUBLE, MPI_MIN, dofHand->comm());
    MPI_Allreduce(&max_d, &max_d, 1, MPI_DOUBLE, MPI_MAX, dofHand->comm());
    MPI_Allreduce(&min_dmin, &min_dmin, 1, MPI_DOUBLE, MPI_MIN, dofHand->comm());
    MPI_Allreduce(&max_U, &max_U, 1, MPI_DOUBLE, MPI_MAX, dofHand->comm());
    MPI_Allreduce(&ave_d, &ave_d, 1, MPI_DOUBLE, MPI_SUM, dofHand->comm());
    MPI_Allreduce(&max_V, &max_V, 1, MPI_DOUBLE, MPI_MAX, dofHand->comm());
    MPI_Allreduce(&max_r, &max_r, 1, MPI_DOUBLE, MPI_MAX, dofHand->comm());
    ave_d /= dofHand->mesh->nPts();

    if(hiperlife::VerboseRank())
    {
        // Create temporal file
        std::string filename = paramStr->getStringParameter(Params::prefix) + "_evolution.txt";
        std::ofstream file;

        // if step 0, create a new file
        if (step == 0)
        {
            file.open(filename, std::ios::out | std::ios::trunc);
            file << "#Step    Time    min_dmin    min_d    max_U    max_d    ave_d    max_V    max_r    sigH    estErrV    areaFrac0.2    areaFrac0.1    areaFrac0.05    integD" << std::endl;
        }
        else
        {
            file.open(filename, std::ios::out | std::ios::app);
        }

        // Write time and dmin
        const double areaR = problem->globalIntegral("areaR");
        file << std::setprecision(10);
        file << step << " " << time << " " << min_dmin << " " << min_d << " " << max_U  << " " << max_d  << " "
             << ave_d <<  " " << max_V << " " << max_r << " " << problem->globalIntegral("sigH")  << " "
             << problem->globalIntegral("estErrV") << " "
             << problem->globalIntegral("areaFrac0.2")/areaR << " "
             << problem->globalIntegral("areaFrac0.1")/areaR << " "
             << problem->globalIntegral("areaFrac0.05")/areaR << " "
             << problem->globalIntegral("integD")/areaR << std::endl;
        file.close();
    }

}

#include "hl_LinearSolver_Direct_MUMPS.h"
hiperlife::SmartPtr<hiperlife::NewtonRaphsonNonlinearSolver> CreateSolver(
        hiperlife::SmartPtr<hiperlife::HiPerProblem>& problem,
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr)
{
    SmartPtr<LinearSolver> linSolver;
    linSolver = Create<MUMPSDirectLinearSolver>();
    linSolver->setHiPerProblem(problem);
    linSolver->setDefaultParameters();
    linSolver->setVerbosity(MUMPSDirectLinearSolver::Verbosity::None);
    linSolver->Update();

    SmartPtr<NewtonRaphsonNonlinearSolver> nonlinSolver = Create<NewtonRaphsonNonlinearSolver>();
    nonlinSolver->setLinearSolver(linSolver);
    nonlinSolver->setResTolerance(1.E-8);
    nonlinSolver->setSolTolerance(1.E-8);
    nonlinSolver->setConvRelTolerance(false);
    nonlinSolver->setMaxNumIterations(paramStr->getIntParameter(Params::solMaxIters));
    nonlinSolver->setResMaximum(1e5);
    nonlinSolver->setPrintIntermInfo(true);
    nonlinSolver->setLineSearchEnergyMethod("Rayleighian");
    nonlinSolver->Update();

    return nonlinSolver;
}


#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>

std::tuple<int, double, double>  ProcessEvolutionFile(const std::string& filename, int targetStep, bool overrideEvol) {
    std::ifstream file(filename);

    if (!file.is_open()) {
        throw std::runtime_error("Could not open file " + filename);
    }

    std::string tempFilename = filename + ".tmp";
    std::ofstream tempFile;
    tempFile.open(tempFilename);
    if (!tempFile.is_open()) {
        throw std::runtime_error("Could not open temporary file " + tempFilename);
    }


    std::string line;
    int prevStep{-1};
    double prevTime{-1};
    int currStep{};
    double currTime{};

    while (std::getline(file, line)) {
        tempFile << line << "\n";

        std::istringstream ss(line);
        std::vector<std::string> tokens;
        std::string token;

        while (ss >> token)
            tokens.push_back(token);

        if (tokens[0][0] == '#') {
            continue;
        }

        currStep = std::stoi(tokens[0]);
        currTime = std::stod(tokens[1]);

        if (currStep == targetStep) {
            std::cout << "Found target step " << targetStep << " with time " << currTime << std::endl;
            break;
        }

        prevStep = currStep;
        prevTime = currTime;
    }

    file.close();
    tempFile.close();

    if (overrideEvol) {
        if (std::rename(tempFilename.c_str(), filename.c_str()) != 0) {
            throw std::runtime_error("Failed to replace the original file with the temporary file.");
        }
    }


    if (prevStep == -1)
        return {currStep, currTime, -1.0};

    return {currStep, currTime, (currTime-prevTime)/(currStep-prevStep)};
}

hiperlife::SmartPtr<hiperlife::ParamStructure> ProcessParameters(int argc, char *argv[])
{
    if (argc == 1)
        return ReadParamsFromCommandLine<Params>();

    const bool file = std::string(argv[1]).compare(0, 2, "--") != 0;
    SmartPtr<ParamStructure> readParams = file ? ReadParamsFromConfigFileAndCommandLine<Params>()
                                               : ReadParamsFromCommandLine<Params>();

    // No reload, just normal start of a simulation
    if (readParams->getStringParameter(Params::reload).empty())
        return readParams;

    // Reload a previous simulation
    SmartPtr<ParamStructure> loadedParams = CreateParamStructure<Params>();
    ReadParamsFromConfigFile<Params>(loadedParams, readParams->getStringParameter(Params::reload));
    ReadParamsFromCommandLine<Params>(loadedParams);
    loadedParams->setStringParameter(Params::loadMesh, readParams->getStringParameter(Params::prefix));

    std::cout << loadedParams->getStringParameter(Params::prefix) << std::endl;

    int step = loadedParams->getIntParameter(Params::step);
    std::string reloadPrefix = readParams->getStringParameter(Params::reload);
    const size_t pos = reloadPrefix.find("_config.txt");
    if (pos != std::string::npos)
        reloadPrefix.erase(pos, std::string("_config.txt").length());
    loadedParams->setStringParameter(Params::loadMesh, reloadPrefix + "_" + to_string(step)+".vtm");

    // Load dt from previous simulation
    std::string evolFilename = reloadPrefix + "_evolution.txt";
    double time{}, dt{};
    int last_step{};
    if(VerboseRank()){
        auto [last_step0, time0, dt0] = ProcessEvolutionFile(evolFilename, step, reloadPrefix == readParams->getStringParameter(Params::prefix));
        time = time0;
        dt = dt0;
        last_step = last_step0;
    }
    MPI_Bcast(&time, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&dt, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&last_step, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (step == -1) {
        loadedParams->setIntParameter(Params::step, last_step);
        loadedParams->setStringParameter(Params::loadMesh, reloadPrefix + "_" + to_string(last_step)+".vtm");
    }

    if (loadedParams->getRealParameter(Params::deltaT) < 0.0)
        loadedParams->setRealParameter(Params::deltaT, dt);

    loadedParams->setRealParameter(Params::time, time);

    return loadedParams;
}

double ScaleMesh(hiperlife::SmartPtr<hiperlife::MeshCreator> meshCreator)
{
    using std::array;
    // Compute the center of mass
    array<double, 3> com{};
    array<double, 3> bbmin{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
    array<double, 3> bbmax{std::numeric_limits<double>::min(), std::numeric_limits<double>::min(), std::numeric_limits<double>::min()};
    for (int i = 0; i < meshCreator->_glob_x_nodes.size()/3; i++)
    {
        const double x = meshCreator->_glob_x_nodes[i*3+0];
        const double y = meshCreator->_glob_x_nodes[i*3+1];
        const double z = meshCreator->_glob_x_nodes[i*3+2];

        com[0] += x; com[1] += y; com[2] += z;
        bbmin[0] = std::min(bbmin[0], x); bbmin[1] = std::min(bbmin[1], y); bbmin[2] = std::min(bbmin[2], z);
        bbmax[0] = std::max(bbmax[0], x); bbmax[1] = std::max(bbmax[1], y); bbmax[2] = std::max(bbmax[2], z);
    }

    MPI_Allreduce(MPI_IN_PLACE,com.data(),3,MPI_DOUBLE,MPI_SUM,meshCreator->comm());
    MPI_Allreduce(MPI_IN_PLACE,bbmin.data(),3,MPI_DOUBLE,MPI_MIN,meshCreator->comm());
    MPI_Allreduce(MPI_IN_PLACE,bbmax.data(),3,MPI_DOUBLE,MPI_MAX,meshCreator->comm());
    array<double, 3> bbox{(bbmax[0]-bbmin[0]), (bbmax[1]-bbmin[1]), (bbmax[2]-bbmin[2])};

    for (int i = 0; i < 3; i++)
        com[i] /= meshCreator->_nPts;

    if (hiperlife::VerboseRank()) {
        std::cout << "Center of mass: " << com[0] << " " << com[1] << " " << com[2] << std::endl;
        std::cout << "Bounding box: x [" << bbmin[0] << ", " << bbmax[0] << "] y [" << bbmin[1] << ", " << bbmax[1]
                  << "] z [" << bbmin[2] << ", " << bbmax[2] << "]" << std::endl;
        std::cout << "Bounding box size: x " << bbox[0] << " y " << bbox[1] << " z " << bbox[2] << std::endl;
    }

    double scale = 2.0/max(bbox[0], bbox[1]);
    meshCreator->scale(scale);

    return scale;
}
