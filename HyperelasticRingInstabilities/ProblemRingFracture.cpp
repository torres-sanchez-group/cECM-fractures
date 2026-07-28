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
        std::cout << "       cECM Hyperelastic ring instabilities: fracture (damage phase field) " << std::endl;
        std::cout << "-----------------------------------------------------------" << std::endl;
    }

    /// Parameter reading and general initialization
    SmartPtr<ParamStructure> paramStr = ProcessParameters(argc, argv);

    hiperlife::SaveParamsToConfigFile(paramStr, paramStr->getStringParameter(Params::prefix) + "_config.txt");

    if (paramStr->getBoolParameter(Params::outputDebug)) {
        std::cout << *paramStr << std::endl;
        if (VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;
    }

    /// Create or load mesh and degrees of freedom. withDamage=true adds the "d" DOF and the
    /// "dmin" node auxiliary field used by the reduced fracture model.
    hiperlife::timer::start("init_dof");
    SmartPtr<DOFsHandler> dofHand = CreateInitialProblemRing2D(paramStr, BasisFuncType::Lagrangian, true);
    setInitialConditions(dofHand, paramStr);

    /// Damage starts fully healthy (d=1); dmin tracks its historical minimum for irreversibility.
    dofHand->setInitialCondition("d", 1.0);
    for (int i = 0; i < dofHand->mesh->loc_nPts(); i++)
        dofHand->nodeAuxF->setValue("dmin", i, IndexType::Local, 1.0);
    dofHand->nodeAuxF->UpdateGhosts();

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

    if (paramStr->getStringParameter(Params::materialModel) == "Neohookean")
        hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingDamageAutodiff<Material::Neohookean>);
    else if (paramStr->getStringParameter(Params::materialModel) == "Gent")
        hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingDamageAutodiff<Material::Gent>);
    else if (paramStr->getStringParameter(Params::materialModel) == "Ogden")
        hiperProbl->setElementFillings("Integ", MechanicalFractureModelElementFillingDamageAutodiff<Material::Ogden>);
    else
        throw std::runtime_error("Material model not implemented");

    hiperProbl->setGlobalIntegrals({"Rayleighian", "RayleighianElastic", "J", "Im2", "phi"}, true);
    hiperProbl->setParameterStructure(paramStr);
    hiperProbl->Update();
    hiperlife::timer::stop("init_hiperproblem");

    /// Create the solver
    hiperlife::timer::start("init_solver");
    SmartPtr<NewtonRaphsonNonlinearSolver> nonLinearSolver;
    nonLinearSolver = CreateSolver(hiperProbl, paramStr);
    nonLinearSolver->setMaxNumIterations(1000);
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
    step++;

    while((t0 + Δt) < maxTime)
    {
        const double time = t0 + Δt;
        if(VerboseRank()) std::cout << "-----------------------------------------------------------" << std::endl;
        if(VerboseRank()) cout << "step: " << step << " t: " << time << " Δt: " << Δt << endl;

        timer::start("time_loop");
        dofHand->nodeDOFs0->setValue(dofHand->nodeDOFs);
        dofHand->UpdateGhosts();
        paramStr->getRealParameter(Params::deltaT) = Δt;
        paramStr->getRealParameter(Params::time) = time;
        paramStr->getIntParameter(Params::step) = step;

        const double maxStretch = paramStr->getRealParameter(Params::maxStretch);
        double stretchRatio = std::min(1.0 + stretchSpeed*time, maxStretch);
        paramStr->getRealParameter(Params::stretchRatio) = stretchRatio;
        setStretchedCoordinates(dofHand, paramStr, stretchRatio);
        dofHand->UpdateGhosts();

        hiperlife::timer::start("solver");
        nonLinearSolver->solve();
        hiperlife::timer::stop("solver");

        hiperlife::timer::stop("time_loop");

        /// Checking the convergence of the solution
        hiperlife::timer::start("postproc");
        if(nonLinearSolver->converged()) {
            /// Damage cannot go below 0, and dmin tracks its historical minimum to enforce
            /// irreversibility (see MechanicalFractureModelElementFillingDamageAutodiff).
            for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
                double d = dofHand->nodeDOFs->getValue("d", i, IndexType::Local);
                if (d < 0.0) {
                    d = 0.0;
                    dofHand->nodeDOFs->setValue("d", i, IndexType::Local, d);
                }
                const double dmin = dofHand->nodeAuxF->getValue("dmin", i, IndexType::Local);
                dofHand->nodeAuxF->setValue("dmin", i, IndexType::Local, std::min(d, dmin));
            }
            dofHand->UpdateGhosts();
            dofHand->nodeAuxF->UpdateGhosts();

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
                if (VerboseRank()) std::cout << "Decrease dt" << std::endl;
                Δt /= stepFactor;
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
