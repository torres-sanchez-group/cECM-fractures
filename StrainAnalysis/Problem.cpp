#include <hl_DistributedMesh.h>
#include <hl_DOFsHandler.h>
#include <hl_MeshLoader.h>
#include <hl_HiPerProblem.h>
#include <hl_LinearSolver_Iterative_AztecOO.h>
#include <hl_LinearSolver_Direct_MUMPS.h>
#include <hl_NonlinearSolver_NewtonRaphson.h>
#include <hl_ParamStructure.h>
#include "hl_Parser.h"
#include "hl_Tensor.h"

#include "Physics.h"
#include "Utils.h"

int main(int argc, char *argv[])
{
    using std::cout, std::endl;
    using namespace hiperlife;

    hiperlife::Init(argc, argv);

    const bool configFile = std::string(argv[1]).compare(0, 2, "--") != 0;
    SmartPtr<ParamStructure> paramStr = configFile ? ReadParamsFromConfigFileAndCommandLine<Params>()
                                             : ReadParamsFromCommandLine<Params>();

    SmartPtr<ParamStructure> simParamStr = CreateParamStructure<SimParams>();
    if (paramStr->getStringParameter(Params::mode) == "phase")
        ReadParamsFromConfigFile<SimParams>(simParamStr, paramStr->getStringParameter(Params::simprefix) + "_config.txt");
    else
        ReadParamsFromConfigFile<SimParams>(simParamStr, paramStr->getStringParameter(Params::simprefix) + "_params.txt");

    paramStr->setStringParameter(Params::bfs, simParamStr->getStringParameter(SimParams::bfs));
    //assert(paramStr->getStringParameter(Params::simprefix) == simParamStr->getStringParameter(SimParams::prefix));
    if (paramStr->getStringParameter(Params::prefix).empty())
        paramStr->setStringParameter(Params::prefix, simParamStr->getStringParameter(SimParams::prefix) + "_stress");

    SaveParamsToConfigFile(paramStr, paramStr->getStringParameter(Params::prefix) + "_config.txt");

    auto files = GetSimulationFiles(paramStr->getStringParameter(Params::simprefix),
                                    paramStr->getStringParameter(Params::ext), paramStr);

    if (files.empty()) {
        std::cerr << "No simulation files found!" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    std::vector<int> mapNewToOld;
    SmartPtr<DOFsHandler> dofHandDef = LoadDofHandler(files[0], *paramStr, mapNewToOld);

    SmartPtr<DOFsHandler> dofHandStrain = Create<DOFsHandler>(dofHandDef->mesh);
    dofHandStrain->setNameTag("dofHandS");
    dofHandStrain->setDOFs({"J",
                            "strain_ref_xx", "strain_ref_xy", "strain_ref_xz", "strain_ref_yy", "strain_ref_yz", "strain_ref_zz",
                            "strain_def_xx", "strain_def_xy", "strain_def_xz", "strain_def_yy", "strain_def_yz", "strain_def_zz",
                            "I", "thickness"});
    dofHandStrain->setNodeAuxF({"Ux", "Uy", "Uz", "d"});
    dofHandStrain->Update();

    SmartPtr<HiPerProblem> hiperProblStress = Create<HiPerProblem>();
    hiperProblStress->setDOFsHandlers({dofHandStrain});
    hiperProblStress->setIntegration("Integ", {"dofHandS"});
    hiperProblStress->setCubatureGauss("Integ", 3);
    hiperProblStress->setElementFillings("Integ", LeastSquares);
    hiperProblStress->setParameterStructure(paramStr);
    hiperProblStress->Update();

    SmartPtr<MUMPSDirectLinearSolver> linSolverStrain = Create<MUMPSDirectLinearSolver>();
    linSolverStrain->setHiPerProblem(hiperProblStress);
    linSolverStrain->setDefaultParameters();
    linSolverStrain->setVerbosity(MUMPSDirectLinearSolver::Verbosity::None);
    linSolverStrain->Update();

    if (hiperlife::VerboseRank()) {
        std::cout << "Total number of files found: " << files.size() << std::endl;
        std::cout << "Total number of files to process: " << files.size() << std::endl;
        std::cout << "Start file: " << files.front() << std::endl;
        std::cout << "Last file:  " << files.back() << std::endl;
    }

    std::string filenameLoadSteps = paramStr->getStringParameter(Params::simprefix) + "_evolution.txt";
    std::ifstream fileLoadSteps;

    std::string filenameOutStrain = paramStr->getStringParameter(Params::prefix) + "_evolution.txt";
    std::ofstream fileOutStrain;

    if (hiperlife::VerboseRank()){
        fileOutStrain.open(filenameOutStrain);
        fileLoadSteps.open(filenameLoadSteps);
    }

    for (auto& file : files)
    {
        hiperlife::timer::start("ProcessFile");
        if (hiperlife::VerboseRank())
            std::cout << file << std::endl;

        hiperlife::timer::start("UpdateDeformation");
        UpdateDeformation(dofHandDef, file, *paramStr, mapNewToOld);
        hiperlife::timer::stop("UpdateDeformation");

        const auto currentIndex = std::stoi(file.substr(paramStr->getStringParameter(Params::simprefix).size() + 1,
                                             file.size() - paramStr->getStringParameter(Params::ext).size() - 1));
        std::cout << file << " -> " << currentIndex << std::endl;

        const string solutionFilename = paramStr->getStringParameter(Params::prefix) + "_"\
                + to_string(currentIndex);
        ComputeStrain(solutionFilename, dofHandDef, dofHandStrain, linSolverStrain);

        if(VerboseRank()) {
            std::string line;
            while (std::getline(fileLoadSteps, line)) {
                if (line.empty())
                    continue;
                if (line[0] == '#') {
                    fileOutStrain << line << std::endl;
                    continue;
                }

                std::istringstream ss(line);
                std::vector<std::string> tokens;
                std::string token;

                while (ss >> token)
                    tokens.push_back(token);

                std::cout << tokens[0] << std::endl;
                if (std::stoi(tokens[0]) == currentIndex) {
                    fileOutStrain << line << std::endl;
                    break;
                }
            }
        }
        hiperlife::timer::stop("ProcessFile");
        hiperlife::timer::output();
    }
    fileOutStrain.close();
    fileLoadSteps.close();

    hiperlife::Finalize();

    return 0;
}

