#include <iostream>
#include <vector>
#include <string>
#include <filesystem>

#include "MeshLoaderFields.h"
#include "Physics.h"
#include "Utils.h"

std::vector<std::string> GetSimulationFiles(const std::string& simPrefix, const std::string& ext,
                                            hiperlife::SmartPtr<hiperlife::ParamStructure> paramStr) {
    std::vector<std::string> simulationFiles;
    std::filesystem::path directoryPath = std::filesystem::current_path();

    const unsigned start = paramStr->getIntParameter(Params::start);
    const unsigned end = paramStr->getIntParameter(Params::end) < 0 ? std::numeric_limits<unsigned>::max() : paramStr->getIntParameter(Params::end);
    const unsigned interval = paramStr->getIntParameter(Params::interval);

    for (auto i = start; i < end; i+=interval)
    {
        std::ostringstream fileNameStream;
        if(paramStr->getBoolParameter(Params::zeroLead))
            fileNameStream << simPrefix << "_" << to_zero_lead(i, 8) << "." << ext;
        else
            fileNameStream << simPrefix << "_" << i << "." << ext;
        std::string fileName = fileNameStream.str();
        std::filesystem::path filePath = directoryPath / fileName;
        std::cout << filePath << std::endl;

        if (std::filesystem::exists(filePath)) {
            simulationFiles.emplace_back(fileName);
        } else {
            break;
        }
    }
    return simulationFiles;
}

hiperlife::SmartPtr<hiperlife::DOFsHandler> LoadDofHandler(const std::string& file,
                                                           hiperlife::ParamStructure& params,
                                                           std::vector<int>& mapNewToOld)
{
    using namespace hiperlife;

    SmartPtr<MeshLoaderFields> meshLoaderRef = Create<MeshLoaderFields>();
    if (params.getStringParameter(Params::bfs) == "ss")
        meshLoaderRef->setMesh(ElemType::Triang, hiperlife::BasisFuncType::SubdivSurfs, 2);
    else if (params.getStringParameter(Params::bfs) == "lin")
        meshLoaderRef->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Linear, 1);
    else if (params.getStringParameter(Params::bfs) == "quad")
        meshLoaderRef->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Lagrangian, 2);
    meshLoaderRef->loadVtk(file, MeshType::Sequential);

    SmartPtr<hiperlife::DistributedMesh> mesh = Create<hiperlife::DistributedMesh>();
    mesh->setMesh(meshLoaderRef);
    mesh->setBalanceMesh(true);
    mesh->setGenerateCreases(true);
    mesh->Update();

    SmartPtr<DOFsHandler> dofHand = Create<DOFsHandler>(mesh);
    dofHand->setNameTag("dofHandS");
    dofHand->setDOFs({"Ux", "Uy", "Uz", "d"});
    dofHand->setNodeAuxF({"sigXX","sigXY","sigXZ","sigYY","sigYZ","sigZZ", "H", "I", "J", "w", "thickness",
                          "strainRefXX", "strainRefXY", "strainRefXZ", "strainRefYY", "strainRefYZ", "strainRefZZ",
                          "strainDefXX", "strainDefXY", "strainDefXZ", "strainDefYY", "strainDefYZ", "strainDefZZ"});
    dofHand->Update();

    // Construct the balance map:
    mapNewToOld.resize(mesh->nPts());
    for (int i = 0; i < mesh->nPts(); i++)
        mapNewToOld[i] = dofHand->mesh->_nodeBalMap->getOldIndex(i);

    for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
        const int glIdx = dofHand->mesh->globalNodeId(i);
        const int oldIdx = mapNewToOld[glIdx];

        const double Ux = meshLoaderRef->getDataFieldNode("Ux", oldIdx);
        dofHand->nodeDOFs->setValue("Ux", i, IndexType::Local, Ux);
        const double Uy = meshLoaderRef->getDataFieldNode("Uy", oldIdx);
        dofHand->nodeDOFs->setValue("Uy", i, IndexType::Local, Uy);
        const double Uz = meshLoaderRef->getDataFieldNode("Uz", oldIdx);
        dofHand->nodeDOFs->setValue("Uz", i, IndexType::Local, Uz);
        if (params.getStringParameter(Params::mode) == "phase") {
            const double d = meshLoaderRef->getDataFieldNode("d", oldIdx);
            dofHand->nodeDOFs->setValue("d", i, IndexType::Local, d);
        }
        else {
            dofHand->nodeDOFs->setValue("d", i, IndexType::Local, 1.0);
        }
    }
    dofHand->UpdateGhosts();

    return dofHand;
}

void UpdateDeformation(hiperlife::SmartPtr<hiperlife::DOFsHandler>& dof, const std::string& file, hiperlife::ParamStructure& params,
                       std::vector<int>& mapNewToOld) {

    using namespace hiperlife;

    SmartPtr<MeshLoaderFields> meshLoaderRef = Create<MeshLoaderFields>();
    if (params.getStringParameter(Params::bfs) == "ss")
        meshLoaderRef->setMesh(ElemType::Triang, hiperlife::BasisFuncType::SubdivSurfs, 2);
    else if (params.getStringParameter(Params::bfs) == "lin")
        meshLoaderRef->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Linear, 1);
    else if (params.getStringParameter(Params::bfs) == "quad")
        meshLoaderRef->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Lagrangian, 2);
    meshLoaderRef->loadVtk(file, MeshType::Sequential);

    for (int i = 0; i < dof->mesh->loc_nPts(); i++) {
        const int glIdx = dof->mesh->globalNodeId(i);
        const int oldIdx = mapNewToOld[glIdx];

        const double Ux = meshLoaderRef->getDataFieldNode("Ux", oldIdx);
        dof->nodeDOFs->setValue("Ux", i, IndexType::Local, Ux);
        const double Uy = meshLoaderRef->getDataFieldNode("Uy", oldIdx);
        dof->nodeDOFs->setValue("Uy", i, IndexType::Local, Uy);
        const double Uz = meshLoaderRef->getDataFieldNode("Uz", oldIdx);
        dof->nodeDOFs->setValue("Uz", i, IndexType::Local, Uz);
        if (params.getStringParameter(Params::mode) == "phase") {
            const double d = meshLoaderRef->getDataFieldNode("d", oldIdx);
            dof->nodeDOFs->setValue("d", i, IndexType::Local, d);
        }
        else {
            dof->nodeDOFs->setValue("d", i, IndexType::Local, 1.0);
        }
    }
    dof->UpdateGhosts();
}

