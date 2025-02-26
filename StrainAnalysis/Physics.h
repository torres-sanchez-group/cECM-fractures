#pragma once
#include <iostream>

#include "hl_DistributedMesh.h"
#include "hl_DOFsHandler.h"
#include "hl_FillStructure.h"
#include "hl_LinearSolver.h"
#include "hl_HiPerProblem.h"

struct Params
{
    enum IntParameters
    {
        start,
        end,
        interval
    };

    enum StringParameters
    {
        ext,
        simprefix,
        mode,
        prefix,
        loadmesh,
        bfs
    };

    enum BoolParameters
    {
        zeroLead
    };

    HL_PARAMETER_LIST DefaultValues{
            {"prefix", ""},
            {"mode", "timedata", {"phase", "pressure", "timedata"}},
            {"bfs", "lin", {"ss", "lin", "quad"}},
            {"ext", "vtm", {"vtm", "vtk", "vtp"}},
            {"start", 0},
            {"interval", 1},
            {"end", -1},
            {"zeroLead", true}
    };
};

struct SimParams
{
    enum StringParameters
    {
        prefix,
        bfs
    };

    HL_PARAMETER_LIST DefaultValues{
            {"bfs", "lin", {"ss", "lin", "quad"}},
            {"prefix", ""},
    };
};

void ComputeStrain(const std::string& outputFile,
                   hiperlife::SmartPtr<hiperlife::DOFsHandler>& fieldSol,
                   hiperlife::SmartPtr<hiperlife::DOFsHandler>& fiedlStress,
                   const hiperlife::SmartPtr<hiperlife::LinearSolver>& linSolverStress);

void LeastSquares(hiperlife::FillStructure& fillStr);

static std::string to_zero_lead(const int value, const unsigned precision)
{
    std::ostringstream oss;
    oss << std::setw(precision) << std::setfill('0') << value;
    return oss.str();
}
