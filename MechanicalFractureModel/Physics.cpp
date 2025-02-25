#include <hl_Math.h>
#include <hl_Tensor.h>

#include "EvolvingSurfaceInterpolation.h"
#include "MeshLoaderFields.h"
#include "Physics.h"

void MechanicalFractureModelElementFilling(hiperlife::FillStructure& fillStr)
{
    using namespace std;
    using namespace hiperlife;
    using ttl::tensor, ttl::wrapper;
    using ttl::all, ttl::range, ttl::Identity3;
    using ttl::antisym3D;
    using ttl::index::I, ttl::index::K;
    using ttl::index::a, ttl::index::b, ttl::index::c, ttl::index::e;
    using ttl::index::α, ttl::index::β;

    SubFillStructure& subFill = fillStr["dofHand"];

    int pDim    = subFill.pDim;
    int numDOFs = subFill.numDOFs;
    int numAuxF = subFill.numAuxF;
    int eNN = subFill.eNN;

    /// Element data initialization
    // Nodal data
    wrapper<double,2> nborDOFs(subFill.nborDOFs.data(),eNN,numDOFs);
    wrapper<double,2> nborDOFs0(subFill.nborDOFs0.data(),eNN,numDOFs);
    wrapper<double,2> nborAuxF(subFill.nborAuxF.data(),eNN, numAuxF);
    wrapper<double,1>   bfs(subFill.nborBFs(),eNN);
    wrapper<double,2>  Dbfs(subFill.nborBFsDers(1),eNN,pDim);
    wrapper<double,2> Bk(fillStr.Bk(0).data(),eNN,numDOFs);
    wrapper<double,4> Ak(fillStr.Ak(0,0).data(),eNN,numDOFs,eNN,numDOFs);

    // Geometrical quantities in the reference configuration
    tensor<double,2>     DxR =  Dbfs.T() * nborAuxF(all,range(0,2));
    tensor<double,1>  crossR = DxR(1,all) * ttl::antisym3D * DxR(0,all);
    double             jacR  = sqrt(crossR*crossR);
    tensor<double,2> metricR = DxR * DxR.T();
    tensor<double,2> imetricR = metricR.inv();

    // Geometrical quantities in the deformed configuration of the previous time step
    tensor<double,1>      x0 =  bfs * (nborAuxF(all,range(0,2))+nborDOFs0(all,range(0,2)));
    tensor<double,2>     Dx0 =  Dbfs.T() * (nborAuxF(all,range(0,2))+nborDOFs0(all,range(0,2)));
    tensor<double,1>  cross0 = Dx0(1,all) * antisym3D * Dx0(0,all);
    double             jac0  = sqrt(cross0*cross0);
    tensor<double,1> normal0 = cross0/jac0;
    tensor<double,2> metric0 = Dx0 * Dx0.T();
    tensor<double,2> imetric0 = metric0.inv();

    // Geometrical quantities in the deformed configuration of the current time step
    tensor<double,1>      x =  bfs * (nborAuxF(all,range(0,2))+nborDOFs(all,range(0,2)));
    tensor<double,2>     Dx =  Dbfs.T() * (nborAuxF(all,range(0,2))+nborDOFs(all,range(0,2)));
    tensor<double,1>  cross = Dx(1,all) * antisym3D * Dx(0,all);
    double             jac  = sqrt(cross*cross);
    tensor<double,2> metric = Dx * Dx.T();
    tensor<double,2> imetric = metric.inv();

    // First-order derivatives of geometric quantities with respect to nodal positions
    tensor<double,4> dmetric = (Dbfs(I,a) * Dx(b,α) + Dbfs(I,b) * Dx(a,α))(I,α,a,b);
    tensor<double,4> dimetric = - dmetric(I,α,c,e) * imetric(c,a) * imetric(e,b);
    tensor<double,4> dmetric_C0C0 =(dmetric(I,α,c,e) * imetric0(c,a) * imetric0(e,b))(I,α,a,b);
    tensor<double,2> djac = 0.5 * jac * dmetric(I,α,a,b) * imetric(a,b);

    // Second-order derivatives of geometric quantities with respect to nodal positions
    tensor<double,6> ddmetric = ((Dbfs(I,a) * Dbfs(K,b) + Dbfs(I,b) * Dbfs(K,a)) * Identity3(α,β))(I,α,K,β,a,b);
    tensor<double,4> ddjac = 0.5 * jac * (ddmetric(I,α,K,β,a,b) * imetric(a,b) + dmetric(I,α,a,b) * dimetric(K,β,a,b)) + 0.5 * dmetric(I,α,a,b) * imetric(a,b) * djac(K,β);

    // Damage associated functions and its derivatives
    const double damage = nborDOFs(all,3) * bfs;        /// Damage function in the current time, α in the paper
    const double damage0 = nborDOFs0(all,3) * bfs;      /// Damage function in the previous time
    const double damageMin = nborAuxF(all, 3) * bfs;    /// Minimum of the damage function over time
    tensor<double,1> Dd = nborDOFs(all,3) * Dbfs;

    // Time step
    const double Δt = fillStr.getRealParameter(Params::deltaT);


    /// Elastic energy SM Eq. 3
    const double lame1 = fillStr.getRealParameter(Params::lame1) * Δt;
    const double lame2 = fillStr.getRealParameter(Params::lame2) * Δt;
    const double J = jac/jacR;
    const double I1 = imetricR(a,b) * metric(a,b);
    tensor<double, 2> dI1 = product(imetricR,dmetric,{{0,2},{1,3}});
    tensor<double, 4> ddI1 = product(imetricR,ddmetric,{{0,4},{1,5}});
    const double elastic_energy = lame1 * (I1-2.0 - 2.0 * log(J)) + lame2 * (J-1.)*(J-1.);


    /// Degradation function SM Eq. 13
    const double c0 = fillStr.getRealParameter(Params::criticalEnergy);
    const double critical_energy = c0 * Δt;
    const double κ = fillStr.getRealParameter(Params::kappa)* Δt;
    const double slope = κ / critical_energy; //g'(1)
    const double g = degradation(damage, slope);
    tensor<double, 1> dg = d_degradation(damage, slope) * bfs;
    tensor<double, 2> ddg = dd_degradation(damage, slope) * outer(bfs, bfs);


    /// Elastic energy SM Eq. 12
    double rayleighian = jacR * g * elastic_energy;
    Bk(all, range(0,2)) +=  g * (jacR * lame1 * dI1 - 2.0 * jacR * lame1 / jac * djac + lame2 * 2.0 * (J-1) * djac);
    Bk(all, 3) +=  jacR * elastic_energy * dg;

    Ak(all,range(0, 2),all,range(0,2)) +=  g * (jacR * lame1 * ddI1 + lame2 * 2.0 * ((J-1) * ddjac + outer(djac,djac)/jacR) - jacR*2.0 * lame1 * (ddjac/jac - outer(djac,djac)/jac/jac));
    Ak(all, 3, all, 3) +=  jacR * elastic_energy * ddg;
    Ak(all, range(0,2), all, 3) += outer(jacR * lame1 * dI1 - 2.0 * jacR * lame1 / jac * djac + lame2 * 2.0 * (J-1) * djac,dg);
    Ak(all, 3, all, range(0,2)) += outer(dg, jacR * lame1 * dI1 - 2.0 * jacR * lame1 / jac * djac + lame2 * 2.0 * (J-1) * djac);


    /// Viscosity SM Eq. 9
    const double viscosity = fillStr.getRealParameter(Params::viscosity);
    tensor<double,2> rodt = metric - metric0;
    tensor<double,2> rodt_C0C0 = imetric0 * rodt * imetric0;
    rayleighian += jac0 * viscosity * damage0 * rodt(a,b) * rodt_C0C0(a,b);

    Bk(all,range(0,2))(I,α) +=  jac0 * viscosity * damage0 * 2.0 * rodt_C0C0(a,b) * dmetric(I,α,a,b);
    Ak(all,range(0,2),all,range(0,2))(I,α,K,β) +=  jac0 * viscosity * damage0 * 2.0 * (dmetric_C0C0(I,α,a,b) * dmetric(K,β,a,b) + rodt_C0C0(a,b) * ddmetric(I,α,K,β,a,b));


    /// Computing the target velocity
    tensor<double, 1> Vtarget(3);
    Vtarget(α) = nborAuxF(all, range(4,6))(I,α) * bfs(I);
    tensor<double, 1> normal = normal0;


    /// Friction SM Eq. 9
    const double η = fillStr.getRealParameter(Params::friction);
    tensor<double,1> V = x-x0;
    tensor<double,2> proj = Identity3(α, β) -normal(α)*normal(β);
    rayleighian += 0.5 * jac0 * η * damage0 * (V-Vtarget) * proj * (V-Vtarget);
    Bk(all,range(0,2))(I,α) +=  jac0 * η * damage0 * bfs(I) * proj(α,β) *  (V-Vtarget)(β);
    Ak(all,range(0,2),all,range(0,2))(I,α,K,β) +=  jac0 * η * damage0 * bfs(I) * bfs(K) * proj(α,β);


    /// Imposing myocardium deformation SM Eq. 24
    const double penaltyShape = damage0 * fillStr.getRealParameter(Params::penaltyShape);
    auto projGaussPt = static_cast<PenaltyInterpolationGaussPoints*>(fillStr.paramStr->vparam[0]);
    auto xInterN1_vec = projGaussPt->xcppGaussPt(fillStr._subFills[0]->elemID, fillStr._subFills[0]->kPt);
    wrapper<double, 1> xInterN1(xInterN1_vec.data(), 3);
    rayleighian += 0.5 * jac0 * Δt * penaltyShape * (x-xInterN1)(α) * normal(α) * (x-xInterN1)(β) * normal(β);
    Bk(all,range(0,2))(I, α) += jac0 *  Δt * penaltyShape * bfs(I) * (x-xInterN1)(β) * normal(β) * normal(α);
    Ak(all,range(0,2),all,range(0,2))(I, α, K, β) += jac0 * Δt * penaltyShape * bfs(I) * normal(α) * bfs(K) * normal(β);


    /// Degradation potential SM Eq. 12
    const double lensh = fillStr.getRealParameter(Params::lensh);
    const double γ = 0.5 * κ * lensh * lensh;   // kappa is already multiplied by Δt
    double λ = fillStr.getRealParameter(Params::lambda);
    rayleighian += jacR * (κ * (1.0-damage) + 0.5 * γ * Dd * imetricR * Dd);
    Bk(all,3) += jacR * (-κ * bfs + γ * Dbfs * imetricR * Dd);
    Ak(all,3,all,3) += jacR * (γ * Dbfs * imetricR * Dbfs.T());


    /// Degradation potential SM Eq. 14
    rayleighian += jacR * 0.5 * λ * (damage - damage0) * (damage - damage0);
    Bk(all,3) += jacR * λ * (damage - damage0) * bfs;
    Ak(all,3,all,3) += jacR * λ * outer(bfs,bfs);


    /// Imposing damage irreversibility (weakly)  SM Eq. 24
    if(damage > damageMin) {
        const double penaltyReheal = fillStr.getRealParameter(Params::penaltyReheal) * Δt;
        rayleighian += jacR * penaltyReheal * (damage-damageMin) * (damage-damageMin) * (damage-damageMin)/3.0;
        Bk(all,3) += jacR * penaltyReheal * (damage-damageMin) * (damage-damageMin) * bfs;
        Ak(all,3,all,3) += jacR * penaltyReheal * 2.0 * (damage-damageMin) * outer(bfs,bfs);
    }


    /// Computation of global quantities, mainly for debugging and postprocessing
    fillStr.addToGlobalIntegral("Rayleighian", rayleighian);
    tensor<double, 2> stress = 2.0 / J * (lame1 * imetricR + lame2 * (J - 1.) * J * imetric - lame1 * imetric);
    const double sigH = 2.0 * metric(I, K) * stress(I, K);
    fillStr.addToGlobalIntegral("sigH", jacR * sigH);
    fillStr.addToGlobalIntegral("estErrV", jacR*sigH / penaltyShape);
    if(damage < 0.20) fillStr.addToGlobalIntegral("areaFrac0.2", jacR);
    if(damage < 0.10) fillStr.addToGlobalIntegral("areaFrac0.1", jacR);
    if(damage < 0.05) fillStr.addToGlobalIntegral("areaFrac0.05", jacR);
    fillStr.addToGlobalIntegral("areaR", jacR);
    fillStr.addToGlobalIntegral("integD", jacR * damage);
}

void setInitialConditions(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand, hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr)
{
    using namespace hiperlife;

    dofHand->setInitialCondition("d", 1.0);
    //dofHand->nodeAuxF->setValue("dmin",1-sqrt(2.0*paramStr->getRealParameter(Params::kappa)/paramStr->getRealParameter(Params::penalty_reheal)));
    dofHand->nodeAuxF->setValue("dmin", "d", dofHand->nodeDOFs);
    dofHand->UpdateGhosts();

    dofHand->nodeAuxF->setValue("xR", "Field_0", dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->setValue("yR", "Field_1", dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->setValue("zR", "Field_2", dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->UpdateGhosts();
}


#include <vtkSmartPointer.h>
#include <vtkUnstructuredGrid.h>
#include <vtkPoints.h>
#include <vtkDoubleArray.h>
void SetFieldsAsCoordinates(vtkSmartPointer<vtkUnstructuredGrid> unstructuredGrid) {
    // Retrieve the fields xR, yR, zR from the point data
    vtkSmartPointer<vtkDoubleArray> xR =
            vtkDoubleArray::SafeDownCast(unstructuredGrid->GetPointData()->GetArray("xR"));
    vtkSmartPointer<vtkDoubleArray> yR =
            vtkDoubleArray::SafeDownCast(unstructuredGrid->GetPointData()->GetArray("yR"));
    vtkSmartPointer<vtkDoubleArray> zR =
            vtkDoubleArray::SafeDownCast(unstructuredGrid->GetPointData()->GetArray("zR"));

    if (!xR || !yR || !zR) {
        std::cerr << "One or more fields (xR, yR, zR) are missing or not of type vtkDoubleArray." << std::endl;
        return;
    }

    // Ensure all arrays have the same number of elements
    vtkIdType numPoints = xR->GetNumberOfTuples();
    if (yR->GetNumberOfTuples() != numPoints || zR->GetNumberOfTuples() != numPoints) {
        std::cerr << "Fields xR, yR, zR must have the same number of tuples." << std::endl;
        return;
    }

    // Create a new vtkPoints object to hold the coordinates
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();

    // Populate vtkPoints with coordinates from the fields
    for (vtkIdType i = 0; i < numPoints; ++i) {
        double x = xR->GetValue(i);
        double y = yR->GetValue(i);
        double z = zR->GetValue(i);
        points->InsertNextPoint(x, y, z);
    }

    // Set the points to the unstructured grid
    unstructuredGrid->SetPoints(points);
}

#include <vtkKdTreePointLocator.h>
void loadCheckpointFields(hiperlife::SmartPtr<hiperlife::DOFsHandler> dofHand, hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr)
{
    using namespace hiperlife;

    SmartPtr<MeshLoaderFields> meshLoader = Create<MeshLoaderFields>();
    meshLoader->loadAllProcs(true);
    meshLoader->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Lagrangian, 1);
    meshLoader->loadVtk(paramStr->getStringParameter(Params::loadMesh), MeshType::Sequential);

    // Set the reference configuration of the mesh as the coordinate to match current state of the DistMesh
    SetFieldsAsCoordinates(meshLoader->unstructuredGrid);

    // Create VTK locator
    vtkSmartPointer<vtkKdTreePointLocator> _pointLocator = vtkSmartPointer<vtkKdTreePointLocator>::New();
    _pointLocator->SetDataSet(meshLoader->unstructuredGrid);
    _pointLocator->BuildLocator();

    for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
        const auto point = dofHand->mesh->nodeCoords(i, IndexType::Local);
        vtkIdType idLoadedMesh = _pointLocator->FindClosestPoint(point.data());

        const double Ux = meshLoader->getDataFieldNode("Ux", int(idLoadedMesh));
        const double Uy = meshLoader->getDataFieldNode("Uy", int(idLoadedMesh));
        const double Uz = meshLoader->getDataFieldNode("Uz", int(idLoadedMesh));
        const double d = meshLoader->getDataFieldNode("d", int(idLoadedMesh));
        const double dmin = meshLoader->getDataFieldNode("dmin", int(idLoadedMesh));
        const double xR = meshLoader->getDataFieldNode("xR", int(idLoadedMesh));
        const double yR = meshLoader->getDataFieldNode("yR", int(idLoadedMesh));
        const double zR = meshLoader->getDataFieldNode("zR", int(idLoadedMesh));

        dofHand->nodeDOFs->setValue("Ux", i, hiperlife::IndexType::Local, Ux);
        dofHand->nodeDOFs->setValue("Uy", i, hiperlife::IndexType::Local, Uy);
        dofHand->nodeDOFs->setValue("Uz", i, hiperlife::IndexType::Local, Uz);
        dofHand->nodeDOFs->setValue("d", i, hiperlife::IndexType::Local, d);
        dofHand->nodeAuxF->setValue("dmin", i, hiperlife::IndexType::Local, dmin);
        dofHand->nodeAuxF->setValue("xR", i, hiperlife::IndexType::Local, xR);
        dofHand->nodeAuxF->setValue("yR", i, hiperlife::IndexType::Local, yR);
        dofHand->nodeAuxF->setValue("zR", i, hiperlife::IndexType::Local, zR);
        dofHand->mesh->_nodeData->setValue(0, i, IndexType::Local, xR+Ux);
        dofHand->mesh->_nodeData->setValue(1, i, IndexType::Local, yR+Uy);
        dofHand->mesh->_nodeData->setValue(2, i, IndexType::Local, zR+Uz);

    }

    dofHand->UpdateGhosts();
    dofHand->mesh->_nodeData->UpdateGhosts();
}
