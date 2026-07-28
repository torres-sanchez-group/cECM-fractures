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
 * @brief Read the input parameters, either from a configuration file (plus command-line
 *        overrides) or from the command line alone.
 * @param argc Number of arguments from commandline.
 * @param argv Arguments from commandline.
 * @return Smart pointer to the parameter structure.
 */
hiperlife::SmartPtr<hiperlife::ParamStructure> ProcessParameters(int argc, char *argv[]);

/**
 * @brief Create the non-linear solver for the problem.
 * @param problem Problem to solve.
 * @param paramStr Parameters used in the simulation, including the solver parameters.
 * @param lineSearch Line-search method: "energy", "residual" or "none".
 * @return Smart pointer to the solver.
 */
hiperlife::SmartPtr<hiperlife::NewtonRaphsonNonlinearSolver> CreateSolver(
        hiperlife::SmartPtr<hiperlife::HiPerProblem>& problem,
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, const std::string& lineSearch = "energy");

/**
 * @brief Builds the annulus mesh (genAnnulus) and DOFsHandler shared by every problem in this app.
 * @param paramStr Simulation parameters (thickness, meshH, IcNoise, ...).
 * @param bfs Basis function type (Lagrangian order 1, or SubdivSurfs order 2).
 * @param withDamage When true (used by the reduced fracture model), the DOFsHandler carries a
 *        third DOF "d" (damage) and a fifth node auxiliary field "dmin" (historical minimum of
 *        d, used to enforce damage irreversibility), on top of the usual "Ux","Uy" and
 *        "xR","yR","xS","yS".
 * @return Smart pointer to the DOFsHandler, with its mesh already built and updated.
 */
hiperlife::SmartPtr<hiperlife::DOFsHandler> CreateInitialProblemRing2D(
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, hiperlife::BasisFuncType bfs, bool withDamage = false);

/**
 * @brief Computes the mean-ratio shape quality of every element in the current (deformed)
 *        configuration and stores it in the "MeshQuality" element auxiliary field.
 *        q = 1 for an equilateral triangle and q -> 0 as the element degenerates.
 * @param dofHand DOFsHandler whose mesh holds the (deformed) node coordinates. Must have
 *                "MeshQuality" registered as an element auxiliary field.
 * @return Smallest element quality over all ranks.
 */
double computeMeshQuality(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand);

/**
 * @brief Detects the buckling onset and writes the per-step border, thickness and instability
 *        diagnostics. The onset fires on a sharp relative jump in the border amplitude, in the
 *        excess-length measure eps, or on a border self-intersection.
 * @param hiperProbl Problem holding the global integrals reported in the summary.
 * @param dofHand DOFsHandler whose mesh holds the deformed node coordinates.
 * @param paramStr Simulation parameters; reads the current step, time and load factor.
 * @return Step at which the onset was detected, or -1 if it has not happened yet. Broadcast to
 *         all ranks so callers can take a collective stop decision; safe to ignore.
 */
int analyzeSolution(const hiperlife::SmartPtr<hiperlife::HiPerProblem>& hiperProbl,
                    const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand,
                    const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr);
