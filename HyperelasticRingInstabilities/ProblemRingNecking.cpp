#include "hl_DOFsHandler.h"
#include "hl_HiPerProblem.h"
#include "hl_NonlinearSolver_NewtonRaphson.h"
#include "hl_ParamStructure.h"
#include "hl_Parser.h"
#include "hl_StructMeshGenerator.h"
#include "hl_Tensor.h"
#include "hl_Timer.h"

#include "Physics.h"
#include "Utils.h"

int main(int argc, char *argv[])
{
    using namespace std;
    using namespace hiperlife;

    hiperlife::Init(argc, argv);

    if (VerboseRank()) {
        std::cout << "-----------------------------------------------------------" << std::endl;
        std::cout << "       cECM Hyperelastic ring instabilities: necking " << std::endl;
        std::cout << "-----------------------------------------------------------" << std::endl;
    }

    /// Parameter reading and general initialization
    SmartPtr<ParamStructure> paramStr = ProcessParameters(argc, argv);

    hiperlife::SaveParamsToConfigFile(paramStr, paramStr->getStringParameter(Params::prefix) + "_config.txt");

    if (paramStr->getBoolParameter(Params::outputDebug)) {
        std::cout << *paramStr << std::endl;
        if (VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;
    }

    /// Create or load mesh and degres of freedom
    hiperlife::timer::start("init_dof");
    SmartPtr<DOFsHandler> dofHand = CreateInitialProblemRing2D(paramStr, BasisFuncType::SubdivSurfs);
    setInitialConditions(dofHand, paramStr);

    /// Setting boundary conditions at the outer border
    dofHand->setBoundaryCondition("Ux", MAxis::Xmax, 0.0);
    dofHand->setBoundaryCondition("Uy", MAxis::Xmax, 0.0);
    dofHand->UpdateGhosts();

    hiperlife::timer::stop("init_dof");

    /// Create the HiPerProblem structure that manage the physics of the problem
    hiperlife::timer::start("init_hiperproblem");
    SmartPtr<HiPerProblem> hiperProbl = Create<HiPerProblem>();
    hiperProbl->setDOFsHandlers({dofHand});
    hiperProbl->setIntegration("Integ", {"dofHand"});
    hiperProbl->setCubatureGauss("Integ", 3);

    const bool regularization = paramStr->getRealParameter(Params::regL) > 1e-8;
    {
        if (paramStr->getStringParameter(Params::materialModel) == "Neohookean") {
            if (regularization)
                hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingSofteningAutodiff<Material::Neohookean, true, true>);
            else
                hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingSofteningAutodiff<Material::Neohookean, false, true>);
        }
        else if (paramStr->getStringParameter(Params::materialModel) == "Gent") {
            if (regularization)
                hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingSofteningAutodiff<Material::Gent, true, true>);
            else
                hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingSofteningAutodiff<Material::Gent, false, true>);
        }
        else if (paramStr->getStringParameter(Params::materialModel) == "Ogden") {
            if (regularization)
                hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingSofteningAutodiff<Material::Ogden, true, true>);
            else
                hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingSofteningAutodiff<Material::Ogden, false, true>);
        }
        else
            throw std::runtime_error("Material model not implemented");
    }

    hiperProbl->setGlobalIntegrals({"Rayleighian", "RayleighianElastic", "ViscousEnergy", "J", "Im2", "phi"}, true);
    hiperProbl->setParameterStructure(paramStr);
    hiperProbl->Update();
    hiperlife::timer::stop("init_hiperproblem");

    /// Create the solver (MUMPS direct linear solver + Newton-Raphson).
    hiperlife::timer::start("init_solver");
    SmartPtr<NewtonRaphsonNonlinearSolver> nonLinearSolver;
    nonLinearSolver = CreateSolver(hiperProbl, paramStr);
    hiperlife::timer::stop("init_solver");

    /// Init variables related to time loop
    double maxTime = paramStr->getRealParameter(Params::maxTime);
    double& Δt = paramStr->getRealParameter(Params::deltaT);

    int step{paramStr->getIntParameter(Params::step)};

    double t0 = paramStr->getRealParameter(Params::time);
    const double stretchSpeed = paramStr->getRealParameter(Params::stretchSpeed);

    if (VerboseRank()) std::cout << "Time from step " << step << ": " << t0 << std::endl;
    if (VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;

    hiperProbl->FillLinearSystem();
    analyzeSolution(hiperProbl, dofHand, paramStr);

    /// Time loop
    const double stepFactor = 1.25;
    int stepLastNonConv{-1};
    double residualLastNonConv{1e-8};
    const double relaxTol = paramStr->getRealParameter(Params::relaxTol);
    const int maxRelaxIters = paramStr->getIntParameter(Params::maxRelaxIters);
    step++;

    while((t0 + Δt) < maxTime)
    {
        const double time = t0 + Δt;
        if(VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;
        if(VerboseRank()) cout << "step: " << step << " t: " << time << " Δt: " << Δt << endl;

        timer::start("time_loop");
        paramStr->getRealParameter(Params::deltaT) = Δt;
        paramStr->getRealParameter(Params::time) = time;
        paramStr->getIntParameter(Params::step) = step;

        const double maxStretch = paramStr->getRealParameter(Params::maxStretch);
        double stretchRatio = std::min(1.0 + stretchSpeed*time, maxStretch);
        paramStr->getRealParameter(Params::stretchRatio) = stretchRatio;
        setStretchedCoordinates(dofHand, paramStr, stretchRatio);
        dofHand->UpdateGhosts();

        /// Relax at fixed load (same viscous relaxation as ProblemRingCompression): each solve is
        /// one viscous step from the previous relax iterate; stop once the viscous energy is
        /// negligible next to the elastic energy.
        bool newtonFailed = false;
        bool relaxConverged = false;
        int relaxIter = 0;
        for (; relaxIter < maxRelaxIters; relaxIter++)
        {
            dofHand->nodeDOFs0->setValue(dofHand->nodeDOFs);
            dofHand->UpdateGhosts();

            hiperlife::timer::start("solver");
            nonLinearSolver->solve();
            hiperlife::timer::stop("solver");

            if (!nonLinearSolver->converged()) { newtonFailed = true; break; }

            const double elasticEnergy = std::abs(hiperProbl->globalIntegral("RayleighianElastic"));
            const double viscousEnergy = hiperProbl->globalIntegral("ViscousEnergy");
            if (VerboseRank()) std::cout << "  relax " << relaxIter << " ViscousEnergy: " << viscousEnergy << " RayleighianElastic: " << elasticEnergy << std::endl;
            if (viscousEnergy < relaxTol * std::max(elasticEnergy, 1e-12)) { relaxConverged = true; relaxIter++; break; }
        }

        hiperlife::timer::stop("time_loop");

        /// Checking the convergence of the solution
        hiperlife::timer::start("postproc");
        if(!newtonFailed) {
            if (VerboseRank() && !relaxConverged)
                std::cout << "Relaxation hit maxRelaxIters (" << maxRelaxIters << ") without reaching relaxTol" << std::endl;

            /// Set new real coordinates
            for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
                const double Ux = dofHand->nodeDOFs->getValue("Ux",i,IndexType::Local);
                const double Uy = dofHand->nodeDOFs->getValue("Uy",i,IndexType::Local);
                const double xS = dofHand->nodeAuxF->getValue("xS", i, IndexType::Local);
                const double yS = dofHand->nodeAuxF->getValue("yS", i, IndexType::Local);
                dofHand->mesh->_nodeData->setValue(0,i, IndexType::Local, xS + Ux);
                dofHand->mesh->_nodeData->setValue(1,i, IndexType::Local, yS + Uy);
            }
            dofHand->mesh->_nodeData->UpdateGhosts();
            /// analyzeSolution must run with the pre-increment step still in paramStr: its first
            /// call then has step == 0, which is what triggers the _instability.csv header write.
            analyzeSolution(hiperProbl, dofHand, paramStr);

            step++;
            paramStr->setIntParameter(Params::step, step);

            t0 = time;
        }
        else
        {
            /// If the solution does not converge, we decrease the time step
            if (VerboseRank()) std::cout << "Non converged: "  << nonLinearSolver->solutionError() << std::endl;

            double errorQuotient = residualLastNonConv / nonLinearSolver->solutionError();
            if (step == stepLastNonConv and errorQuotient < 2.0)
            {
                if (VerboseRank()) std::cout << "Decrease dt and increase max iters" << std::endl;
                Δt /= stepFactor;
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

    hiperlife::timer::output();

    hiperlife::Finalize();
    return 0;
}
