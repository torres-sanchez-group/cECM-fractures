#include <hl_Math.h>
#include <hl_Tensor.h>
#include <hl_Timer.h>

#include "Physics.h"

void ComputeStrain(const std::string& outputFile,
                   hiperlife::SmartPtr<hiperlife::DOFsHandler>& fieldSol,
                   hiperlife::SmartPtr<hiperlife::DOFsHandler>& fiedlStress,
                   const hiperlife::SmartPtr<hiperlife::LinearSolver>& linSolverStress)
{
    using namespace hiperlife;
    SmartPtr<DistributedMesh> disMesh = fieldSol->mesh;

    fiedlStress->nodeAuxF->setValue(fieldSol->nodeDOFs);
    fiedlStress->UpdateGhosts();

    hiperlife::timer::start("Solver");
    linSolverStress->solve();
    linSolverStress->UpdateSolution();
    hiperlife::timer::stop("Solver");

    hiperlife::timer::start("OutputPreProc");
    fieldSol->nodeAuxF->setValue(fiedlStress->nodeDOFs);
    for(int idx = 0; idx < disMesh->loc_nPts(); idx++)
    {
        disMesh->_nodeData->addValue(0,idx,IndexType::Local,fieldSol->nodeDOFs->getValue(0,idx,IndexType::Local));
        disMesh->_nodeData->addValue(1,idx,IndexType::Local,fieldSol->nodeDOFs->getValue(1,idx,IndexType::Local));
        disMesh->_nodeData->addValue(2,idx,IndexType::Local,fieldSol->nodeDOFs->getValue(2,idx,IndexType::Local));
    }
    disMesh->_nodeData->UpdateGhosts();
    fieldSol->UpdateGhosts();
    hiperlife::timer::stop("OutputPreProc");

    hiperlife::timer::start("Output");
    fieldSol->printFileVtk(outputFile,true, 0.0,{},{});
    hiperlife::timer::stop("Output");

    hiperlife::timer::start("OutputPostProc");
    for(int idx = 0; idx < disMesh->loc_nPts(); idx++)
    {
        disMesh->_nodeData->addValue(0,idx,IndexType::Local,-fieldSol->nodeDOFs->getValue(0,idx,IndexType::Local));
        disMesh->_nodeData->addValue(1,idx,IndexType::Local,-fieldSol->nodeDOFs->getValue(1,idx,IndexType::Local));
        disMesh->_nodeData->addValue(2,idx,IndexType::Local,-fieldSol->nodeDOFs->getValue(2,idx,IndexType::Local));
    }
    fieldSol->UpdateGhosts();
    disMesh->_nodeData->UpdateGhosts();
    hiperlife::timer::stop("OutputPostProc");

}


void LeastSquares (hiperlife::FillStructure& fillStr) {
    using namespace std;
    using namespace hiperlife;
    using namespace hiperlife::Tensor;

    SubFillStructure &subFill = fillStr["dofHandS"];
    int pDim = subFill.pDim;
    int numDOFs = subFill.numDOFs;
    int numAuxF = subFill.numAuxF;
    int eNN = subFill.eNN;

    wrapper<double, 2> nborCoords(subFill.nborCoords.data(), eNN, 3);
    wrapper<double, 2> nborAuxF(subFill.nborAuxF.data(), eNN, numAuxF);
    tensor<double, 2> deforNodes = nborAuxF(ttl::all, ttl::range(0, 2));

    wrapper<double, 1> bfs(subFill.nborBFs(), eNN);
    wrapper<double, 2> Dbfs(subFill.nborBFsGrads(), eNN, pDim);

    // Computing reference metric
    tensor<double, 2> DxR = Dbfs.T() * nborCoords;
    tensor<double, 1> crossR = DxR(1, all) * antisym3D * DxR(0, all);
    double jacR = sqrt(crossR * crossR);
    tensor<double, 2> metricR = DxR * DxR.T();
    tensor<double, 2> imetricR = metricR.inv();

    // Computing deformed metric
    tensor<double, 2> Dx = Dbfs.T() * (nborCoords + deforNodes);
    tensor<double, 1> cross = Dx(1, all) * antisym3D * Dx(0, all);
    double jac = sqrt(cross * cross);
    tensor<double, 2> metric = Dx * Dx.T();
    tensor<double, 2> imetric = metric.inv();

    // Computing invariants
    double J = jac / jacR;
    double I1 = product(imetricR, metric, {{0, 0},
                                           {1, 1}});

    // Computing strain
    tensor<double, 2> true_strain_Ref = imetricR*(metric-metricR)*imetricR;
    tensor<double, 2> true_strain_Ref_3D = DxR.T() * true_strain_Ref * DxR;

    tensor<double, 2> true_strain_Def = imetricR-imetric;
    tensor<double, 2> true_strain_Def_3D = Dx.T() * true_strain_Def * Dx;

    // Filling residual / hessian
    wrapper<double, 2> Bk(fillStr.Bk(0).data(), eNN, numDOFs);
    Bk(all, 0) += jacR * bfs * J;
    Bk(all, 1) += jacR * bfs * true_strain_Ref_3D(0, 0);
    Bk(all, 2) += jacR * bfs * true_strain_Ref_3D(0, 1);
    Bk(all, 3) += jacR * bfs * true_strain_Ref_3D(0, 2);
    Bk(all, 4) += jacR * bfs * true_strain_Ref_3D(1, 1);
    Bk(all, 5) += jacR * bfs * true_strain_Ref_3D(1, 2);
    Bk(all, 6) += jacR * bfs * true_strain_Ref_3D(2, 2);
    Bk(all, 7) += jacR * bfs * true_strain_Def_3D(0, 0);
    Bk(all, 8) += jacR * bfs * true_strain_Def_3D(0, 1);
    Bk(all, 9) += jacR * bfs * true_strain_Def_3D(0, 2);
    Bk(all, 10) += jacR * bfs * true_strain_Def_3D(1, 1);
    Bk(all, 11) += jacR * bfs * true_strain_Def_3D(1, 2);
    Bk(all, 12) += jacR * bfs * true_strain_Def_3D(2, 2);
    Bk(all, 13) += jacR * bfs * I1;
    Bk(all, 14) += jacR * bfs * 1.0 / J;

    wrapper<double, 4> Ak(fillStr.Ak(0, 0).data(), eNN, numDOFs, eNN, numDOFs);
    Ak = jacR * outer(bfs, outer(bfs, Identity(numDOFs))).transpose({0, 2, 1, 3});
}
