#pragma once

#include "hl_ConsistencyCheck.h"
#include "hl_DistributedMesh.h"
#include "hl_DOFsHandler.h"
#include "hl_HiPerProblem.h"
#include "hl_ParamStructure.h"
#include "hl_Parser.h"
#include "hl_StructMeshGenerator.h"
#include "hl_Tensor.h"
#include "hl_Timer.h"
#include "hl_NonlinearSolver_NewtonRaphson.h"


/**
 * @brief Outputs information about the current time step in an evolution file.
 * @param dofHand Current state of the degrees of freedom.
 * @param problem Problem with .
 * @param paramStr Structure with the parameters.
 * @param step Current step.
 * @param time Current time.
 */
void outputTemporalEvolution(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand, hiperlife::SmartPtr<hiperlife::HiPerProblem> problem, hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr, int step, double time);

/**
 * @brief Process input parameters and modify them if needed like when the simulation is restarted from a checkpoint.
 * @param argc Number of arguments from commandline.
 * @param argv Arguments from commandline.
 * @return Smart pointer to the parameter structure.
 */
hiperlife::SmartPtr<hiperlife::ParamStructure> ProcessParameters(int argc, char *argv[]);

/**
 * @brief Create the non-linear solver for the problem.
 * @param problem Problem to solve.
 * @param paramStr Parameters used in the simulation, including the solver parameters.
 * @return Smart pointer to the solver.
 */
hiperlife::SmartPtr<hiperlife::NewtonRaphsonNonlinearSolver> CreateSolver(
        hiperlife::SmartPtr<hiperlife::HiPerProblem>& problem,
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr);

/**
 * @brief Scale mesh to (-1, 1) using the maximum of x and y coordinates.
 * @param meshCreator
 * @return scaling factor used
 */
double ScaleMesh(hiperlife::SmartPtr<hiperlife::MeshCreator> meshCreator);
