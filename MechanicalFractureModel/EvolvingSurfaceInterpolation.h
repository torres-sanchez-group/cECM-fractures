#pragma once

#include <iostream>
#include <vector>
#include <string>

#include "hl_Core.h"
#include "hl_DOFsHandler.h"
#include "hl_LinearSolver_Direct_MUMPS.h"

#include "MeshLoaderFields.h"
#include "Physics.h"

/**
 * @class InterpolationStruct
 * @brief Handles interpolation of evolving surface data over time.
 *
 * This class is responsible for managing temporal interpolation of the loaded deformation.
 */
struct InterpolationStruct
{
    InterpolationStruct() = default;

    /**
     * @brief Sets the current simulation time and updates interpolations.
     * @param t The new simulation time.
     */
    void setCurrentTime(double t);

    /**
     * @brief Initializes temporal files for time-dependent simulation parameters.
     *
     * @param paramStr Pointer to the parameter structure.
     */
    void setTemporalFiles(hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr);

    // Getters for current indices and files
    [[nodiscard]] int getCurrentIndexP0() const { return current_idx0; }
    [[nodiscard]] int getCurrentIndexP1() const { return current_idx1; }
    [[nodiscard]] const std::string& getCurrentFile0() const { return p_files[current_idx0]; }
    [[nodiscard]] const std::string& getCurrentFile1() const { return p_files[current_idx1]; }

    // Getters for mesh loaders
    [[nodiscard]] hiperlife::SmartPtr<hiperlife::MeshLoaderFields> getCurrentMeshLoader0() const { return meshLoader0; }
    [[nodiscard]] hiperlife::SmartPtr<hiperlife::MeshLoaderFields> getCurrentMeshLoader1() const { return meshLoader1; }

    // Time getters
    [[nodiscard]] double getCurrentTime() const { return current_time; }
    [[nodiscard]] double getTime0() const { return current_idx0 >= 0 ? time[current_idx0] : -1.0; }
    [[nodiscard]] double getTime1() const { return current_idx1 >= 0 ? time[current_idx1] : -1.0; }


    /**
     * @brief Loads a new mesh corresponding to a given time index.
     * @param idx The time index.
     * @param meshLoader Pointer to the mesh loader object.
     */
    void LoadNewMesh(int idx, hiperlife::SmartPtr<hiperlife::MeshLoaderFields>& meshLoader);

    /**
     * @brief Loads the current DOFs handler from stored data.
     */
    void CreateInitialDofh();

    /**
     * @brief Loads the current DOFs handler from stored data.
     */
    void LoadCurrentDofh();


    // Member variables for time management and interpolation
    std::vector<double> time;
    std::vector<double> p_t;
    std::vector<std::string> p_files;
    std::vector<int> mapSimMeshNewToOld;
    std::vector<int> mapPresMeshNewToOld;
    double scaleMesh{1.0};

    double current_time{-1.0};
    std::string pressure_file{};
    std::string pressure_path{};

    hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr;
    hiperlife::SmartPtr<hiperlife::MeshLoaderFields> meshLoader0;
    hiperlife::SmartPtr<hiperlife::MeshLoaderFields> meshLoader1;
    hiperlife::SmartPtr<hiperlife::DistributedMesh> currMesh;
    hiperlife::SmartPtr<hiperlife::DOFsHandler> currDofh;

    double max_time{-1};
    int current_idx0{-1};
    int current_idx1{-1};
};

/**
 * @brief Creates the initial problem setup based on time-dependent data.
 */
hiperlife::SmartPtr<hiperlife::DOFsHandler> CreateInitialProblemFromTimeFile(
        hiperlife::SmartPtr<hiperlife::ParamStructure>&,
        hiperlife::SmartPtr<InterpolationStruct>&);

/**
 * @brief Updates deformation based on time-dependent data.
 */
void setDeformationFromTimeData(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand,
                                    hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr,
                                    hiperlife::SmartPtr<InterpolationStruct> interpStruct,
                                    double time);



/**
 * @class PenaltyInterpolationGaussPoints
 * @brief Handles Gauss point-based interpolation for penalty constraints.
 */
class PenaltyInterpolationGaussPoints
{
  public:
    /**
     * @brief Constructs the penalty interpolation structure.
     */
    PenaltyInterpolationGaussPoints(const hiperlife::SmartPtr<hiperlife::ParamStructure>& params,
                          const hiperlife::SmartPtr<hiperlife::HiPerProblem>& hiperProblem,
                          const hiperlife::SmartPtr<InterpolationStruct>& interpStruct)
    {
        _problemSimulation = hiperProblem;
        _interpStruct = interpStruct;
        _params = params;

        assert(_problemSimulation->_dhands.size() == 1);
        _dofHandSimulation = _problemSimulation->_dhands[0];
    }

    /**
     * @brief Retrieves Gauss points at the current simulation time.
     */
    void GetGaussPointAtCurrentTime();

    /**
     * @brief Outputs the simulated Gauss point list to a file.
     */
    void outputSimGaussPtList(const std::string& file) const;

    /**
     * @brief Outputs the Xcpp Gauss point list to a file.
     */
    void outputXcppGaussPtList(const std::string& file) const;

    [[nodiscard]] std::vector<double> originalGaussPt(int e, int k, hiperlife::IndexType idxType) const
        { return simGaussPtList->coordinate(e, k, idxType); }

    [[nodiscard]] size_t k_index(int elem, int kpt, hiperlife::IndexType idxtype = hiperlife::IndexType::Global, int cubaIdx = 0) const
    {
        const int locE = (idxtype == hiperlife::IndexType::Local) ? elem : _problemSimulation->_dhands[0]->mesh->localElemId(elem);
        //const int nCubas = simGaussPtList->cubaOffset[locE + 1] - simGaussPtList->cubaOffset[locE];
        //if (cubaIdx >= nCubas)
        //    throw std::runtime_error("Integration: The cubature index " + std::to_string(cubaIdx) + " does not exist.");
        const int count = simGaussPtList->cubaOffset[locE];
        const size_t index = kpt + (simGaussPtList->kOffset[count + cubaIdx]);
        return index;
    }


    [[nodiscard]] std::vector<double> vtGaussPt(int e, int k) const
    {
        const int idx = k_index(e, k, hiperlife::IndexType::Global) + _kPointsMyOffset;
        assert(idx < vtGaussVtList.size());
        return vtGaussVtList[idx];
    }

    [[nodiscard]] std::vector<double> xcppGaussPt(int e, int k) const
    {
        const int idx = k_index(e, k, hiperlife::IndexType::Global) + _kPointsMyOffset;
        assert(idx < xcppGaussPtList.size());
        return xcppGaussPtList[idx];
    }

public:
    hiperlife::SmartPtr<hiperlife::ListKPoints> simGaussPtList;
    std::vector<std::vector<double>> xcppGaussPtList;
    std::vector<std::vector<double>> vtGaussVtList;
    std::vector<int> _kPointsProc;
    int _kPointsMyOffset{0};

    hiperlife::SmartPtr<InterpolationStruct> _interpStruct;
    hiperlife::SmartPtr<hiperlife::ParamStructure> _params;

    hiperlife::SmartPtr<hiperlife::HiPerProblem> _problemSimulation;
    hiperlife::SmartPtr<hiperlife::DOFsHandler> _dofHandSimulation;
};


