#pragma once
#include <iostream>

#include "hl_DistributedMesh.h"
#include "hl_FillStructure.h"
#include "hl_DOFsHandler.h"
#include "hl_HiPerProblem.h"
#include "hl_MeshLoader.h"

/// Parameters for the model
struct Params
{
    enum RealParameters
    {
        lame1,              // Elastic lame 1
        lame2,              // Elastic lame 2
        lambda,             // Damage dissipation
        lensh,              // Fracture sharpness, l in the paper
        kappa,              // Elastic energy release
        friction,           // Friction coefficient, ξ in the paper
        penaltyReheal,      // Penalty for rehealing, Kp in the paper
        beatingAmplitude,   // Normalization factor that can be applied to the amplitude of the beating
        frequency,          // Frequency of the beating, ω in the paper.
        criticalEnergy,     // Critical energy for the phase field, w_crit in the paper
        penaltyShape,       // Penalty to impose the normal velocity, K_s in the paper
        defMeshScale,       // Scale factor for the mesh, -1 means automatic scaling to fit the domain (-1, 1) at x or y
        maxTime,            // Maximum simulation time
        time,               // Current simulation time
        deltaT,             // Time step
        dLimitStopSim,      // Damage limit to stop the simulation (-1 means no limit)
    };

    enum IntParameters
    {
        step,               // Current step
        outEvery,           // Output every n steps
        solMaxIters         // Maximum number of iterations for the solver
    };

    enum StringParameters
    {
        prefix,             // Prefix for the output files
        loadMesh,           // Mesh to load
        timeFile,           // File with the beating evolution that we want to impose
        bcsD,               // Boundary conditions for the damage field, free or healthy (d=1)
        reload,             // File to reload
    };

    enum BoolParameters
    {
        outputDebug,        // Output debug information
    };

    HL_PARAMETER_LIST DefaultValues
    {
        {"lame1", 1.0},
        {"lame2", 1.0},
        {"lambda", 1.0},
        {"lensh", 0.05},
        {"kappa", 0.5},
        {"viscosity", 0.0},
        {"friction", 50.0},
        {"penaltyReheal", 2.E3},
        {"beatingAmplitude", 1.0},
        {"frequency", 2.5},
        {"criticalEnergy", 0.16},
        {"penaltyShape", 1.e5},
        {"defMeshScale", 0.04},
        {"maxTime", 200.0},
        {"time", 0.0},
        {"deltaT", -1.0},
        {"dLimitStopSim", -1.0},
        {"step", 0},
        {"outEvery", 10},
        {"solMaxIters", 10},
        {"prefix", "cecm_fractures"},
        {"loadMesh", ""},
        {"timeFile", ""},
        {"bcsd", "free", {"free", "healthy"}},
        {"reload", ""},
        {"outputDebug", false},
    };
};


/**
 * @brief Element function where the mechanical fracture model is implemented.
 *
 * @param fillStr This structure is used by hiperlife to communicate information in and out from the element function.
 */
void MechanicalFractureModelElementFilling(hiperlife::FillStructure& fillStr);

/**
 * @brief Degradation potential function.
 * @param x damage function
 * @param s slope of the degradation potential
 * @return value of the degradation potential
 */
inline double degradation(double x, double s)
{
    double x2 = x*x;
    return x2/(x2+s*(1-x)*(2-x));
}

/**
 * @brief Derivative of the degradation potential function.
 * @param x damage function
 * @param s slope of the degradation potential
 * @return value of the derivative of the degradation potential
 */
inline double d_degradation(double x, double s)
{
    double x2 = x*x;
    double den = s*(-2 + x)*(-1 + x) + x2;
    return (s*(4 - 3*x)*x)/(den*den);
}

/**
 * @brief Second derivative of the degradation potential function.
 * @param x damage function
 * @param s slope of the degradation potential
 * @return value of the second derivative of the degradation potential
 */
inline double dd_degradation(double x, double s)
{
    double x2 = x*x;
    double den = s*(-2 + x)*(-1 + x) + x2;
    return (2*s*(4*s - 6*(1 + s)*x2 + 3*(1 + s)*x2*x))/(den*den*den);
}

/**
 * Setting initial conditions for the degrees of freedom and auxiliary fields.
 * @param dofHand handler of the degrees of freedom
 * @param paramStr parameters of the model
 */
void setInitialConditions(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand, hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr);

/**
 * Methods that loads the fields from a checkpoint file.
 * @param dofHand handler of the degrees of freedom
 * @param paramStr parameters of the model
 */
void loadCheckpointFields(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand, hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr);
