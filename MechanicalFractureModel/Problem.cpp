#include "hl_DOFsHandler.h"
#include "hl_HiPerProblem.h"
#include "hl_NonlinearSolver_NewtonRaphson.h"
#include "hl_ParamStructure.h"
#include "hl_Parser.h"
#include "hl_StructMeshGenerator.h"
#include "hl_Tensor.h"
#include "hl_Timer.h"

#include "EvolvingSurfaceInterpolation.h"
#include "Physics.h"
#include "Utils.h"

int main(int argc, char *argv[])
{
    using namespace std;
    using namespace hiperlife;

    hiperlife::Init(argc, argv);

    if (VerboseRank()) {
        std::cout << "-----------------------------------------------------------" << std::endl;
        std::cout << "                    cECM Fracture model" << std::endl;
        std::cout << "-----------------------------------------------------------" << std::endl;
    }

    /// Parameter reading and general initialization
    SmartPtr<ParamStructure> paramStr = ProcessParameters(argc, argv);
    paramStr->vparam.resize(1, nullptr);

    hiperlife::SaveParamsToConfigFile(paramStr, paramStr->getStringParameter(Params::prefix) + "_config.txt");

    if (paramStr->getBoolParameter(Params::outputDebug)) {
        std::cout << *paramStr << std::endl;
        if (VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;
    }

    SmartPtr<InterpolationStruct> interpolationStr;
    if (paramStr->getStringParameter(Params::timeFile).empty()) {
        std::cerr << " Error: timeFile is empty" << std::endl;
        hiperlife::Finalize();
        exit(1);
    }

    /// Create or load mesh and degres of freedom
    hiperlife::timer::start("init_dof");
    SmartPtr<DOFsHandler> dofHand = CreateInitialProblemFromTimeFile(paramStr, interpolationStr);
    if (paramStr->getStringParameter(Params::reload).empty())
        setInitialConditions(dofHand, paramStr);
    else
        loadCheckpointFields(dofHand, paramStr);

    /// Set boundary conditions for the damage field
    if (paramStr->getStringParameter(Params::bcsD) == "healthy") {
        if (VerboseRank()) std::cout << "Imposing healthy boundary conditions for d" << std::endl;
        for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
            if (dofHand->mesh->nodeCrease(i, IndexType::Local) > 0)
                dofHand->setBoundaryCondition("d", i, IndexType::Local, 0.0);
        }
    } else {
        if (VerboseRank()) std::cout << "Free boundary conditions for d" << std::endl;
    }
    dofHand->UpdateGhosts();
    hiperlife::timer::stop("init_dof");

    /// Create the HiPerProblem structure that manage the physics of the problem
    hiperlife::timer::start("init_hiperproblem");
    SmartPtr<HiPerProblem> hiperProbl = Create<HiPerProblem>();
    hiperProbl->setDOFsHandlers({dofHand});
    hiperProbl->setIntegration("Integ", {"dofHand"});
    hiperProbl->setCubatureGauss("Integ", 3);
    hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFilling);
    hiperProbl->setGlobalIntegrals({"Rayleighian", "sigH", "estErrV", "areaFrac0.2", "areaFrac0.1", "areaFrac0.05", "areaR", "integD"});
    hiperProbl->setParameterStructure(paramStr);
    hiperProbl->Update();
    hiperlife::timer::stop("init_hiperproblem");

    /// Create penalty interpolation structure that will handle the beating evolution that we impose
    hiperlife::timer::start("init_penalty");
    SmartPtr<PenaltyInterpolationGaussPoints> penaltyGaussPoints;
    penaltyGaussPoints = Create<PenaltyInterpolationGaussPoints>(paramStr, hiperProbl, interpolationStr);
    paramStr->vparam[0] = static_cast<void*>(penaltyGaussPoints.get());
    hiperlife::timer::stop("init_penalty");

    /// Create the solver
    hiperlife::timer::start("init_solver");
    SmartPtr<NewtonRaphsonNonlinearSolver> nonLinearSolver = CreateSolver(hiperProbl, paramStr);
    hiperlife::timer::stop("init_solver");

    /// Init variables related to time loop
    double time = paramStr->getRealParameter(Params::time);
    double maxTime = paramStr->getRealParameter(Params::maxTime) / paramStr->getRealParameter(Params::frequency);
    double& Δt = paramStr->getRealParameter(Params::deltaT);
    Δt = Δt > 0.0 ? Δt : 0.01 / paramStr->getRealParameter(Params::frequency);
    double maxΔt = paramStr->getRealParameter(Params::deltaT);

    int step{paramStr->getIntParameter(Params::step)};
    dofHand->nodeAuxF->setValue("endUtx", 0.0);
    dofHand->nodeAuxF->setValue("endUty", 0.0);
    dofHand->nodeAuxF->setValue("endUtz", 0.0);

    if (VerboseRank()) std::cout << "Time from step " << step << ": " << time << std::endl;
    if (VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;


    hiperlife::timer::start("deformation");
    interpolationStr->setCurrentTime(time);
    setDeformationFromTimeData(dofHand, paramStr, interpolationStr, time);
    penaltyGaussPoints->GetGaussPointAtCurrentTime();
    hiperlife::timer::stop("deformation");

    if (paramStr->getStringParameter(Params::reload).empty()) {
        // Put endUtx, endUty, endUtz in the nodeDOFs as Initial conditions
        dofHand->nodeDOFs->setValue("Ux", "endUtx", dofHand->nodeAuxF);
        dofHand->nodeDOFs->setValue("Uy", "endUty", dofHand->nodeAuxF);
        dofHand->nodeDOFs->setValue("Uz", "endUtz", dofHand->nodeAuxF);
        dofHand->UpdateGhosts();
        // endUtx, endUty, endUtz as Initial conditions
        dofHand->mesh->_nodeData->addValue(0, 0, dofHand->nodeDOFs);
        dofHand->mesh->_nodeData->addValue(1, 1, dofHand->nodeDOFs);
        dofHand->mesh->_nodeData->addValue(2, 2, dofHand->nodeDOFs);
        dofHand->mesh->_nodeData->UpdateGhosts();

        hiperProbl->FillLinearSystem();
        outputTemporalEvolution(dofHand, hiperProbl, paramStr, step, time);
    }

    dofHand->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_" + to_string(step),true, time,{},{});
    if (!interpolationStr.is_null() and paramStr->getBoolParameter(Params::outputDebug)) {
        interpolationStr->currDofh->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_ref_" + to_string(step),true, time,{},{});
    }

    /// Time loop
    const double stepFactor = 1.2;
    double dtLastConv{Δt};
    int stepLastNonConv{-1};
    double residualLastNonConv{1e-8};
    while(time < maxTime)
    {
        if(VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;
        if(VerboseRank()) cout << "step: " << step << " t: " << time << " Δt: " << Δt << endl;

        timer::start("time_loop");
        dofHand->nodeDOFs0->setValue(dofHand->nodeDOFs);
        paramStr->getRealParameter(Params::deltaT) = Δt;
        paramStr->getRealParameter(Params::time) = time;
        paramStr->getIntParameter(Params::step) = step;

        /// Update the penalty interpolation structure with the target time
        hiperlife::timer::start("penalty");
        setDeformationFromTimeData(dofHand, paramStr, interpolationStr, time+Δt);
        penaltyGaussPoints->GetGaussPointAtCurrentTime();
        dofHand->nodeDOFs->setValue("Ux", "endUtx", dofHand->nodeAuxF);
        dofHand->nodeDOFs->setValue("Uy", "endUty", dofHand->nodeAuxF);
        dofHand->nodeDOFs->setValue("Uz", "endUtz", dofHand->nodeAuxF);
        dofHand->UpdateGhosts();
        hiperlife::timer::stop("penalty");

        /// Solve the problem
        hiperlife::timer::start("solver");
        nonLinearSolver->solve();
        hiperlife::timer::stop("solver");

        hiperlife::timer::stop("time_loop");

        /// Checking the convergence of the solution
        hiperlife::timer::start("postproc");
        if(nonLinearSolver->converged()) {
            dtLastConv = Δt;
            double min_dmin = 100;
            double min_d = 100;
            for(int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
                const double d = dofHand->nodeDOFs->getValue("d",i,IndexType::Local);
                if (d < 0.0)
                    dofHand->nodeDOFs->setValue("d", i ,IndexType::Local, 0.0);

                const double dmin = dofHand->nodeAuxF->getValue("dmin",i,IndexType::Local);
                dofHand->nodeAuxF->setValue("dmin", i, IndexType::Local, min(d,dmin));
                min_dmin = min(min_dmin, dmin);
                min_d = min(min_d, d);
            }

            MPI_Allreduce(MPI_IN_PLACE, &min_dmin, 1, MPI_DOUBLE, MPI_MIN, dofHand->comm());
            MPI_Allreduce(MPI_IN_PLACE, &min_d, 1, MPI_DOUBLE, MPI_MIN, dofHand->comm());
            if (VerboseRank()) std::cout << "Minimum d: " << min_d << " (" << min_d << ")" << std::endl;
            if (min_d < paramStr->getRealParameter(Params::dLimitStopSim)) {
                if (VerboseRank()) std::cout << "Minimum d: " << min_d << " -> Stopping simulation." << std::endl;
                outputTemporalEvolution(dofHand, hiperProbl, paramStr, step, time);
                dofHand->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_" + to_string(step),true, time,{},{});
                break;
            }

            /// Save next time interpolation for debug
            if (!interpolationStr.is_null())
            for (int i = 0; i < interpolationStr->currDofh->mesh->loc_nPts(); i++) {
                const double xR = interpolationStr->currDofh->nodeAuxF->getValue("xR",i,IndexType::Local);
                const double yR = interpolationStr->currDofh->nodeAuxF->getValue("yR",i,IndexType::Local);
                const double zR = interpolationStr->currDofh->nodeAuxF->getValue("zR",i,IndexType::Local);
                const double Uxt = interpolationStr->currDofh->nodeAuxF->getValue("Uxt",i,IndexType::Local);
                const double Uyt = interpolationStr->currDofh->nodeAuxF->getValue("Uyt",i,IndexType::Local);
                const double Uzt = interpolationStr->currDofh->nodeAuxF->getValue("Uzt",i,IndexType::Local);

                const double meshScale = interpolationStr->scaleMesh;
                interpolationStr->currDofh->nodeAuxF->setValue("xtN1", i, IndexType::Local, xR*meshScale + Uxt);
                interpolationStr->currDofh->nodeAuxF->setValue("ytN1", i, IndexType::Local, yR*meshScale + Uyt);
                interpolationStr->currDofh->nodeAuxF->setValue("ztN1", i, IndexType::Local, zR*meshScale + Uzt);
            }

            time += Δt;
            paramStr->getRealParameter(Params::time) = time;
            step++;
            paramStr->setIntParameter(Params::step, step);
            if(nonLinearSolver->numberOfIterations() < 5)
                Δt *=stepFactor;
            Δt = min(Δt, maxΔt);
            nonLinearSolver->setMaxNumIterations(paramStr->getIntParameter(Params::solMaxIters));

            /// Set new real coordinates
            for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
                const double Ux = dofHand->nodeDOFs->getValue("Ux",i,IndexType::Local);
                const double Uy = dofHand->nodeDOFs->getValue("Uy",i,IndexType::Local);
                const double Uz = dofHand->nodeDOFs->getValue("Uz",i,IndexType::Local);
                const double xR = dofHand->nodeAuxF->getValue("xR", i, IndexType::Local);
                const double yR = dofHand->nodeAuxF->getValue("yR", i, IndexType::Local);
                const double zR = dofHand->nodeAuxF->getValue( "zR", i, IndexType::Local);
                dofHand->mesh->_nodeData->setValue(0,i, IndexType::Local, xR + Ux);
                dofHand->mesh->_nodeData->setValue(1,i, IndexType::Local, yR + Uy);
                dofHand->mesh->_nodeData->setValue(2,i, IndexType::Local,  zR + Uz);
            }
            dofHand->mesh->_nodeData->UpdateGhosts();

            hiperlife::timer::start("output");
            if (step % paramStr->getIntParameter(Params::outEvery) == 0) {
                dofHand->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_" + to_string(step),true, time,{},{});
                dofHand->printFileVtk(paramStr->getStringParameter(Params::prefix) + "_last",true, time,{},{});

                if (!interpolationStr.is_null() and paramStr->getBoolParameter(Params::outputDebug)) {
                    interpolationStr->currDofh->printFileVtk(
                            paramStr->getStringParameter(Params::prefix) + "_ref_" + to_string(step), true, time, {},
                            {});
                }

                outputTemporalEvolution(dofHand, hiperProbl, paramStr, step, time);
            }
            hiperlife::timer::stop("output");
            if (VerboseRank()) std::cout << "Last step time comp time: " << timer::getTime("time_loop") / static_cast<double>(step) << std::endl;
            //timer::output();
        }
        else
        {
            /// If the solution does not converge, we decrease the time step
            if (VerboseRank()) std::cout << "Non converged: "  << nonLinearSolver->solutionError() << std::endl;

            double errorQuotient = residualLastNonConv / nonLinearSolver->solutionError();
            if (step == stepLastNonConv and errorQuotient < 2.0)
            {
                if (VerboseRank()) std::cout << "Increase dt and increase max iters" << std::endl;
                Δt = dtLastConv;
                nonLinearSolver->setMaxNumIterations(paramStr->getIntParameter(Params::solMaxIters)*10);
            }
            else
            {
                if (VerboseRank()) std::cout << "Changing dt: " << Δt << " -> ";
                Δt /= stepFactor;
                if (VerboseRank()) std::cout << Δt << " ("<< stepFactor << ")" << std::endl;
            }
            stepLastNonConv = step;
            residualLastNonConv = nonLinearSolver->solutionError();

            dofHand->nodeDOFs->setValue(dofHand->nodeDOFs0);
            dofHand->UpdateGhosts();

            /// If the time step is too small, we stop the simulation
            if (Δt < 1e-7) {
                if (VerboseRank()) std::cout << "Time step too small, exiting..." << std::endl;
                break;
            }
        }
        hiperlife::timer::stop("postproc");
        if (paramStr->getBoolParameter(Params::outputDebug))
            hiperlife::timer::output();
    }
    hiperlife::Finalize();

    return 0;
}
