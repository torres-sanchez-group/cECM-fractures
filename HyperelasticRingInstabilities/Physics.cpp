#include <hl_Math.h>
#include <hl_Tensor.h>

#include "Physics.h"


void setInitialConditions(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand, const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr)
{
    dofHand->nodeAuxF->setValue(0, 0, dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->setValue(1, 1, dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->UpdateGhosts();
    dofHand->nodeAuxF->setValue(2, 0, dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->setValue(3, 1, dofHand->mesh->_nodeData);
    dofHand->nodeAuxF->UpdateGhosts();
}

void setStretchedCoordinates(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand, const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, double stretchRatio)
{
    using namespace hiperlife;

    for (int i = 0; i < dofHand->mesh->loc_nPts(); i++) {
        const double xR = dofHand->nodeAuxF->getValue("xR", i, IndexType::Local);
        const double yR = dofHand->nodeAuxF->getValue("yR", i, IndexType::Local);
        dofHand->nodeAuxF->setValue("xS", i, IndexType::Local, xR * stretchRatio);
        dofHand->nodeAuxF->setValue("yS", i, IndexType::Local, yR * stretchRatio);
    }
    dofHand->UpdateGhosts();
}
