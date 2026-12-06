//
// Created by victor on 21/09/2022.
//

#include "TPZH1ApproxCreator.h"
#include "pzcmesh.h"
#include "TPZMaterial.h"
#include "TPZNullMaterial.h"
#include "pzintel.h"
#include "TPZMultiphysicsCompMesh.h"
#include "TPZCompMeshTools.h"
#include "TPZAlgebraicInterface.h"
#include "TPZCompElHDivDuplConnectsBound.h"
#include "pzshapelinear.h"
#include "pzshapetriang.h"
#include "pzshapequad.h"
#include "pzelementgroup.h"
#include <fstream>
#include "pzlog.h"

#ifdef LOG4CXX
static LoggerPtr logger(Logger::getLogger("H1ApproxCreator"));
#endif

TPZH1ApproxCreator::TPZH1ApproxCreator(TPZGeoMesh * gmesh): TPZApproxCreator(gmesh){

}

void TPZH1ApproxCreator::AddHybridizationGeoElements() {
    switch (fHybridType) {
        case HybridizationType::ENone:
            break;
        case HybridizationType::EStandard:
            AddFirstLayerHybridizationGeoElements();
            break;
        case HybridizationType::EStandardSquared:
            AddFirstLayerHybridizationGeoElements();
            AddHybridSquareGeoElements();
            break;
        case HybridizationType::ESemiHybrid:
            AddFirstLayerHybridizationGeoElements();
            SHAddGeoElements();
            break;
        default:
            DebugStop();
            break;
    }
}

void TPZH1ApproxCreator::CheckSetupConsistency(){

    if (fProbType == ProblemType::ENone) {
        std::cout << "You have to set a proper problem type!\n";
        DebugStop();
    }
    else if(fProbType == ProblemType::EStokes) {
        std::cout << "hybrid stokes is not implemented or needs to be checked\n";
        DebugStop();
    }

    if (!fGeoMesh) {
        std::cout << "You have to set a GeoMesh!\n";
        DebugStop();
    }

    if (fMaterialVec.size() == 0){
        std::cout << "You have to set a Material!\n";
        DebugStop();
    }

    if (fHybridType != HybridizationType::ENone){
        if(fGeoMesh->Dimension() == 2 && fExtraInternalPOrder < 2){
            std::cout << "Problem not well-formed";
            DebugStop();
        }
        if(fGeoMesh->Dimension() == 3 && fExtraInternalPOrder < 3){
            std::cout << "Problem not well-formed";
            DebugStop();
        }
    }
    else if(fHybridType == HybridizationType::ENone){
        if(fHybridizationData.fHybridizeBCLevel > 0) {
            std::cout << "You can't hybridize the boundary of this space";
            DebugStop();
        } else if(fIsRBSpaces){
            std::cout << "Currently, there is no support for enhanced spaces on classic H1 approximations.\n\tSetting fIsEnhancedSpaces = 0.\n";
            fIsRBSpaces = 0;
        }
        else if(fExtraInternalPOrder){
            std::cout << "Defining extra polynomial orders for classic H1 spaces makes little sense.\n\tSetting fExtraInternalPOrder = 0.\n";
            fExtraInternalPOrder = 0;
        }
    }

    if(fHybridType == HybridizationType::EStandard && fHybridizationData.fHybridizeBCLevel > 1){
        std::cout << "You can't hybridize twice the boundary of this space";
        DebugStop();
    }
}

/// Adjust the geometric mesh and create the vector of atomic meshes
void TPZH1ApproxCreator::CreateAtomicMeshes(TPZVec<TPZCompMesh *> &meshvec) {
    CheckSetupConsistency();

    if(fHybridType == HybridizationType::ENone){
        std::cout << __PRETTY_FUNCTION__ << "Perhaps TPZH1ApproxCreator::CreateClassicH1ApproximationSpace is more suited for your needs\n.";
        DebugStop();
    }

    if(fHybridType == HybridizationType::EStandard || fHybridType == HybridizationType::EStandardSquared || fHybridType == HybridizationType::ESemiHybrid) {
        ComputePeriferalMaterialIds();
        AddHybridizationGeoElements();
        // {
        //   std::ofstream out("gmesh_hybrid.txt");
        //   fGeoMesh->Print(out);
        // }
    }


    bool isDarcy = fProbType == ProblemType::EDarcy;
    bool isElastic = fProbType == ProblemType::EElastic;
    if (isDarcy || isElastic) {
            fNumMeshes = 2;
    }
    else {
        DebugStop();
    }
    if (fIsRBSpaces) fNumMeshes += 2;

     meshvec.resize(fNumMeshes);
    int countMesh = 0;
    if(HybridType() != HybridizationType::ENone)
        meshvec[countMesh++] = CreateBoundaryHDivSpace();
        meshvec[countMesh++] = CreateL2Space();

    if (fIsRBSpaces){
        int lagMult1 = EDistFlux, lagMult2 = EAvSol;
        meshvec[countMesh++] = CreateConstantSpace(lagMult1);
        meshvec[countMesh++] = CreateConstantSpace(lagMult2);
    }
    
#ifdef PZDEBUG
    if(0)
    {
        std::ofstream out1("gmesh.txt");
        this->fGeoMesh->Print(out1);
        std::ofstream out2("hdivmesh.txt");
        meshvec[0]->Print(out2);
        std::ofstream out3("L2mesh.txt");
        meshvec[1]->Print(out3);
        if(countMesh > 2) {
            std::ofstream out4("DistFluxmesh.txt");
            meshvec[2]->Print(out4);
            std::ofstream out5("AvPressuremesh.txt");
            meshvec[3]->Print(out5);
        }
    }
#endif

    if (countMesh != fNumMeshes) DebugStop();

}


TPZMultiphysicsCompMesh *TPZH1ApproxCreator::CreateApproximationSpace() {
    const bool semiHybrid = fHybridType == HybridizationType::ESemiHybrid;
    fLowOrderFluxHybridized = false;

    TPZManVector<TPZCompMesh *,10> meshvec;
    CreateAtomicMeshes(meshvec);
    auto *cmesh = CreateMultiphysicsSpace(meshvec);

    if (!semiHybrid && fShouldCondense) {
        GroupAndCondenseElements(cmesh);
    }
    cmesh->InitializeBlock();
    cmesh->ComputeNodElCon();

    if (semiHybrid) {
        if (fProbType == ProblemType::EDarcy) {
            if (fShouldHybridizeLowOrderFluxes) {
                HybridizeDarcyLowOrderFluxes(*cmesh);
                fLowOrderFluxHybridized = true;
            }
        } else {
            CtoMFCel fluxPairs;
            const int64_t fluxMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
            ComputeOrthogonalizingRestraints(*cmesh, fluxPairs, fluxMatId, SemiHybridSpace::H1);
            if (fShouldHybridizeLowOrderFluxes) {
                HybridizeLowOrderFluxes(*cmesh, fluxPairs);
                fLowOrderFluxHybridized = true;
            }
        }
        if (fShouldCondense) {
            GroupAndCondenseElements(cmesh);
        }
    }

    return cmesh;
}

TPZCompMesh * TPZH1ApproxCreator::CreateClassicH1ApproximationSpace() {

    CheckSetupConsistency();

    if (fHybridType != HybridizationType::ENone)
    {
      std::cout << __PRETTY_FUNCTION__ << "Perhaps TPZH1ApproxCreator::CreateApproximationSpace is more suited for your needs\n.";
      DebugStop();
    }

    bool isDarcy = fProbType == ProblemType::EDarcy;
    bool isElast = fProbType == ProblemType::EElastic;
    if (!isDarcy && !isElast) {
        DebugStop();
    }


    TPZCompMesh *H1mesh = CreateL2Space();

    if(fShouldCondense) {
        //GroupAndCondenseElements(H1mesh);
        //TPZCompMeshTools::CondenseElements(H1mesh,0,false);
        TPZCompMeshTools::CreatedCondensedElements(H1mesh,0,false);

    }
    return H1mesh;
}

#include "TPZLagrangeMultiplierCS.h"

TPZMultiphysicsCompMesh * TPZH1ApproxCreator::CreateMultiphysicsSpace(TPZManVector<TPZCompMesh *> &meshvec){

    int dim = fGeoMesh->Dimension();
    auto cmesh = new TPZMultiphysicsCompMesh(fGeoMesh);
    cmesh->SetDefaultOrder(fDefaultPOrder);
    cmesh->SetDimModel(dim);

    for (std::pair<int, TPZMaterial*> mat: fMaterialVec)
    {
        TPZBndCondT<STATE> *bnd = dynamic_cast<TPZBndCondT<STATE> *> (mat.second);
        if (!bnd){
            cmesh->InsertMaterialObject(mat.second);
        } else {
            cmesh->InsertMaterialObject(bnd);
        }
    }

    bool isHybrid = fHybridType == HybridizationType::EStandard || fHybridType == HybridizationType::EStandardSquared || fHybridType == HybridizationType::ESemiHybrid;
    if(isHybrid)
        InsertWrapAndLagrangeMaterialObjects(cmesh);

    TPZManVector<int> active(fNumMeshes,1);
    cmesh->ApproxSpace().Style() = TPZCreateApproximationSpace::EMultiphysics;
    cmesh->BuildMultiphysicsSpace(active, meshvec);

    if(isHybrid) {
        InsertInterfaceMaterialObjects(cmesh);
        int rightinterfaceMatId = fHybridizationData.fLagrangeData[0].fRightInterfaceMatId;
        int leftinterfaceMatId = fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId;
        auto *rintf = cmesh->FindMaterial(rightinterfaceMatId);
        TPZLagrangeMultiplierCS<STATE> *rintmat = dynamic_cast<TPZLagrangeMultiplierCS<STATE> *>(rintf);
        auto *lintf = cmesh->FindMaterial(leftinterfaceMatId);
        TPZLagrangeMultiplierCS<STATE> *lintmat = dynamic_cast<TPZLagrangeMultiplierCS<STATE> *>(lintf);
        if(fProbType == ProblemType::EDarcy) {
            lintmat->SetMultiplier(-1.);
            rintmat->SetMultiplier(1.);
        } else if(fProbType == ProblemType::EElastic) {
            rintmat->SetMultiplier(1.);
        }
        AddInterfaceComputationalElements(cmesh);
    }
    cmesh->InitializeBlock();
    cmesh->ComputeNodElCon();
    cmesh->CleanUpUnconnectedNodes();
    // {
    //   std::ofstream out("cmesh.txt");
    //   cmesh->Print(out);
    // }
    return cmesh;
}

TPZCompMesh* TPZH1ApproxCreator::CreateConstantSpace(const int &lagMult){
    TPZCompMesh *constMesh = new TPZCompMesh(fGeoMesh);
    constMesh->SetAllCreateFunctionsDiscontinuous();
    constMesh->SetDefaultOrder(0);
    int nstate = 1;
    int meshDim = fGeoMesh->Dimension();
    if(fProbType == ProblemType::EElastic) {
        nstate = meshDim*(meshDim+1)/2;
    }

    std::set<int> volumetricMatIds = GetVolumetricMatIds();
    for(auto it : volumetricMatIds){
        TPZNullMaterial<STATE> *mat = new TPZNullMaterial<STATE>(it,meshDim,nstate);
        constMesh->InsertMaterialObject(mat);
    }

    constMesh->AutoBuild(volumetricMatIds);

    int64_t nc = constMesh->NConnects();
    for(int icon = 0; icon < nc; icon++){
        constMesh->ConnectVec()[icon].SetLagrangeMultiplier(lagMult);
    }
    int64_t nel = constMesh->NElements();
    for(int64_t el = 0; el<nel; el++) {
        TPZCompEl *cel = constMesh->Element(el);
        TPZCompElDisc *disc = dynamic_cast<TPZCompElDisc *>(cel);
        if(!disc) DebugStop();
        disc->SetFalseUseQsiEta();
    }
    return constMesh;
}

TPZCompMesh *TPZH1ApproxCreator::CreateL2Space()
{
    TPZCompMesh *L2mesh = new TPZCompMesh(fGeoMesh);
    int dim = fGeoMesh->Dimension();
    InsertL2MaterialObjects(L2mesh);
    L2mesh->ApproxSpace().SetAllCreateFunctionsContinuous();
    if(fHybridType != HybridizationType::ENone){
        L2mesh->ApproxSpace().CreateDisconnectedElements(true);
    }
    int L2Order = fDefaultPOrder +fExtraInternalPOrder;

    L2mesh->SetDefaultOrder(L2Order);

    std::set<int> volumeMatIds = GetVolumetricMatIds();
    std::set<int> bcMatIds = GetBCMatIds();
    L2mesh->AutoBuild(volumeMatIds);
    if(fHybridType == HybridizationType::ENone) {
        L2mesh->AutoBuild(bcMatIds);
        return L2mesh;
    }

    int lagMult1 = EL2, lagMult2 = EDelayDec;
    // Semi-hybrid spaces keep the initial levels used before flux hybridization.
    if (fShouldCondense && !fIsRBSpaces && fHybridType != HybridizationType::ESemiHybrid) {
        lagMult2 = EAvSol;
    }

    int nrigidconnects = 1;
    if(fProbType == ProblemType::EElastic && dim == 2) nrigidconnects = 2;
    if(fProbType == ProblemType::EElastic && dim == 3) nrigidconnects = 3;
    int64_t nelem = L2mesh->NElements();
    for (int64_t el = 0; el<nelem; el++) {
        TPZCompEl *cel = L2mesh->Element(el);
        TPZGeoEl *gel = cel->Reference();
        int nconnects = cel->NConnects();
        for(int ic = 0; ic<nrigidconnects; ic++) {
            cel->Connect(ic).SetLagrangeMultiplier(lagMult2);
        }
        for (int ic=nrigidconnects; ic<nconnects; ic++) {
            cel->Connect(ic).SetLagrangeMultiplier(lagMult1);
        }
    }
    #ifdef LOG4CXX
    if(logger->isDebugEnabled())
        {
            std::stringstream sout;
            sout << "Number of volumetric pressure elements created " << nelem << std::endl;
            LOGPZ_DEBUG(logger, sout.str())
        }
    #endif
    // se nao condensar tem que mudar o nivel de lagrange multiplier de um connect
    if(fHybridType == HybridizationType::EStandardSquared || fHybridType == HybridizationType::ESemiHybrid)
    {
        std::set<int> matids;
        std::set<int> bcMatIds = GetBCMatIds();
        // if the bc level is 2, then there is a independent primal space on the boundary
        if(fHybridizationData.fHybridizeBCLevel == 2){
            matids = bcMatIds;
        }
        int secondlagrangematid = fHybridizationData.fLagrangeData[1].fLagrangeMatId;
        matids.insert(secondlagrangematid);
        L2mesh->SetDefaultOrder(fDefaultPOrder);
        L2mesh->AutoBuild(matids);
    }

    /// set the lagrange level of the hybridized flux
    int lagMult3 = EHybFlux;
    int64_t nelem_big = L2mesh->NElements();
    for (int64_t el = nelem; el<nelem_big; el++) {
        TPZCompEl *cel = L2mesh->Element(el);
        TPZGeoEl *gel = cel->Reference();
        int nconnects = cel->NConnects();
        for (int ic=0; ic<nconnects; ic++) {
            cel->Connect(ic).SetLagrangeMultiplier(lagMult3);
        }
    }
    #ifdef LOG4CXX
    if(logger->isDebugEnabled())
        {
            std::stringstream sout;
            sout << "Number of lower dimensional pressure elements created " << nelem_big-nelem << std::endl;
            LOGPZ_DEBUG(logger, sout.str())
        }
    #endif

    //Wrap creation. Its connects are contained in the volumetric element, and since the H1 space is broken,
    //it requires special attention.
    if (fHybridType == HybridizationType::EStandard ||  (fHybridType == HybridizationType::EStandardSquared || fHybridType == HybridizationType::ESemiHybrid)) {

#ifdef LOG4CXX
        std::map<int,int> numcreated;
#endif

        auto HasBCNeighbour = [](const TPZGeoElSide &gelside,const std::set<int> &matbc) {
            TPZGeoElSide neighbour(gelside.Neighbour());
            while (neighbour != gelside) {
                int matid = neighbour.Element()->MaterialId();
                if (matbc.find(matid) != matbc.end()) return neighbour;
                neighbour = neighbour.Neighbour();
            }
            return TPZGeoElSide();
        };
        // create elements connected to the pressure elements, the neighbour of each pressure
        // element should be either matwrap or boundary condition
        L2mesh->Reference()->ResetReference();
        L2mesh->ApproxSpace().CreateDisconnectedElements(false);
        int meshdim =  fGeoMesh->Dimension();
        int64_t nel = L2mesh->NElements();
        for (int64_t el = 0; el < nel; el++) {
            TPZCompEl *cel = L2mesh->Element(el);
            if (!cel) continue;
            TPZInterpolatedElement *intel = dynamic_cast<TPZInterpolatedElement *>(cel);
            int porder = intel->GetPreferredOrder();
            TPZGeoEl *gel = cel->Reference();
            if (!gel) DebugStop();
            int matid = gel->MaterialId();
            // loop only over volumetric elements
            if (volumeMatIds.find(matid) == volumeMatIds.end()) continue;
            if (gel->Dimension() != meshdim) {
                DebugStop();
            }
            int nsides = gel->NSides();
            int ncorner = gel->NCornerNodes();
            for (int side = ncorner; side < nsides; side++) {
                if (gel->SideDimension(side) != meshdim - 1) continue;
                TPZGeoElSide gelside(gel, side);
                TPZGeoElSide neighbour = gelside.Neighbour();
                TPZGeoElSide bcneighbour = HasBCNeighbour(gelside, bcMatIds);
                // the boundary condition element should be the first neighbour
                if (fHybridizationData.fHybridizeBCLevel == 0 && bcneighbour && bcneighbour != neighbour) DebugStop();
                if (!bcneighbour && neighbour.Element()->MaterialId() != fHybridizationData.fWrapMatId) DebugStop();
                L2mesh->SetDefaultOrder(porder);
                int dir = gel->NormalOrientation(side);
                int wrapmat = fHybridizationData.fWrapMatId;
                // if neighbour exists then create the wrap conditionally
                {
                    // load the element reference so that the created element will share the connects
                    cel->LoadElementReference();
                    TPZGeoEl *neighgel = neighbour.Element();
                    if(neighgel->Reference()) DebugStop();
                    int64_t index;
                    TPZCompEl *bc_cel = L2mesh->ApproxSpace().CreateCompEl(neighgel, *L2mesh);
                    // reset the references so that future elements will not share connects
#ifdef LOG4CXX
                    numcreated[neighbour.Element()->MaterialId()]++;
#endif
                    gel->ResetReference();
                    bc_cel->Reference()->ResetReference();
                }
            }
        }

#ifdef LOG4CXX
        if(logger->isDebugEnabled())
    {
        std::stringstream sout;
        sout << __PRETTY_FUNCTION__ << std::endl;
        for(auto it : numcreated) sout << "Material ID " << it.first << " number of elements created " << it.second << std::endl;
        LOGPZ_DEBUG(logger,sout.str())
    }
#endif
    }
    return L2mesh;
}

void TPZH1ApproxCreator::AddInterfaceComputationalElements(TPZMultiphysicsCompMesh *mphys)
{
#ifdef LOG4CXX
    std::map<int,int> numcreated;
#endif
    TPZGeoMesh *gmesh = mphys->Reference();
    int meshdim = gmesh->Dimension();
    gmesh->ResetReference();
    mphys->LoadReferences();
    for (auto &it : fHybridizationData.fInterfaces) {
        int64_t leftindex = it.second.fLeft;
        int64_t rightindex = it.second.fRight;
        TPZGeoEl *leftgel = fGeoMesh->Element(leftindex);
        TPZGeoEl *rightgel = fGeoMesh->Element(rightindex);
        TPZGeoEl *interfacegel = fGeoMesh->Element(it.first);
        if(leftgel->Dimension() != meshdim-1 || rightgel->Dimension() != meshdim-1) {
            DebugStop();
        }
        TPZCompEl *leftcel = leftgel->Reference();
        TPZCompEl *rightcel = rightgel->Reference();
        if(!leftcel || !rightcel) {
            DebugStop();
        }
        int nsides = leftgel->NSides();
        TPZCompElSide leftcelside(leftcel,nsides-1);
        TPZCompElSide rightcelside(rightcel,nsides-1);
        int interfacematid = interfacegel->MaterialId();

        new TPZMultiphysicsInterfaceElement(*mphys,interfacegel,leftcelside,rightcelside);
#ifdef LOG4CXX
            numcreated[interfacematid]++;
#endif
    }
#ifdef LOG4CXX
    if(logger->isDebugEnabled())
    {
        std::stringstream sout;
        sout << __PRETTY_FUNCTION__ << "Number of computational interface elements created by material id\n";
        for(auto it : numcreated) sout << "Material id " << it.first << " number of elements created " << it.second << std::endl;
        LOGPZ_DEBUG(logger, sout.str())
    }
#endif
}

void TPZH1ApproxCreator::AddInterfaceComputationalElementsBackup(TPZMultiphysicsCompMesh *mphys)
{
#ifdef LOG4CXX
    std::map<int,int> numcreated;
#endif
    TPZGeoMesh *gmesh = mphys->Reference();
    gmesh->ResetReference();
    mphys->LoadReferences();
    int64_t nel = mphys->NElements();
    std::set<int> bcMatIds = GetBCMatIds();
    for (int64_t el = 0; el < nel; el++) {
        TPZCompEl *cel = mphys->Element(el);
        if(!cel) continue;
        TPZGeoEl *gel = cel->Reference();
        int matid = gel->MaterialId();
//        if(matid != fH1Hybrid.fMatWrapId.first && matid != fH1Hybrid.fMatWrapId.second) continue;
        if(matid == fHybridizationData.fWrapMatId)
        {
            TPZCompEl *fluxel = FindHDivNeighbouringElement(cel);
            TPZGeoEl *fluxgel = fluxel->Reference();
            TPZGeoElSide gelside(gel);
            TPZGeoElSide neighbour = gelside.Neighbour();
            int neighmat = neighbour.Element()->MaterialId();
            int leftinterfacematid = fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId;
            int rightinterfacematid = fHybridizationData.fLagrangeData[0].fRightInterfaceMatId;
            if(neighmat != leftinterfacematid && neighmat != rightinterfacematid)
            {
                DebugStop();
            }
            // determine if the interface should be positive or negative...
            int interfacematid = neighmat;
            int64_t index;
            TPZCompElSide celwrap(cel,gel->NSides()-1);
            TPZGeoElSide fluxgelside(fluxgel);
            TPZCompElSide fluxside = fluxgelside.Reference();
//            std::cout << "Creating interface from wrap element " << gel->Index() << " using neighbour " << neighbour.Element()->Index() <<
//             " and flux element " << fluxgel->Index() << std::endl;
            if(neighbour.Element()->Reference()) DebugStop();
            //TODO: Should we support more general interface classes?
            new TPZMultiphysicsInterfaceElement(*mphys,neighbour.Element(),celwrap,fluxside);
#ifdef LOG4CXX
            numcreated[neighmat]++;
#endif
        }
        int lagrangematid = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
        if((fHybridType == HybridizationType::EStandardSquared || fHybridType == HybridizationType::ESemiHybrid) && matid == lagrangematid)
        {
            TPZGeoElSide gelsideflux(gel);
            TPZGeoElSide neighbour = gelsideflux.Neighbour();
            int secondleftinterfacematid = fHybridizationData.fLagrangeData[1].fLeftInterfaceMatId;
            // we only handle the flux element neighbour to second lagrange multiplier
            if(neighbour.Element()->MaterialId() != secondleftinterfacematid) continue;
            // @TODO handle the secondright material id
            TPZGeoElSide anteriorSecondInterface = neighbour; // Second interface before second Lagrange Multiplier
            TPZGeoElSide secondLagrange = anteriorSecondInterface.Neighbour();
            int secondlagrangematid = fHybridizationData.fLagrangeData[1].fLagrangeMatId;
            if(secondLagrange.Element()->MaterialId() != secondlagrangematid)
            {
                // If there is no other interface neighour, this must be a boundary element
                int pressmatid = secondLagrange.Element()->MaterialId();
                if(bcMatIds.find(pressmatid) == bcMatIds.end()) DebugStop();
            }
            else {
                TPZGeoElSide posteriorSecondInterface = secondLagrange.Neighbour();
                if(posteriorSecondInterface.Element()->MaterialId() !=  secondleftinterfacematid) DebugStop();
                // @TODO handle the right interface material id
                // now we have to find the second flux element
                TPZGeoElSide lagrangeCandidate = posteriorSecondInterface.HasNeighbour(lagrangematid);
                // if the fluxelement found is the first flux element
                if(lagrangeCandidate == gelsideflux) {
                    // we did not find a distinct flux element
                    // we have to find a larger (lower level) flux element
                    lagrangeCandidate = gelsideflux.HasLowerLevelNeighbour(lagrangematid);
                    if(!lagrangeCandidate)
                    {
                        TPZManVector<REAL,3> x(3,0.);
                        gelsideflux.CenterX(x);
                        std::cout << "gelsideflux center " << x << std::endl;
                        lagrangeCandidate = gelsideflux.HasLowerLevelNeighbour(lagrangematid);
                        DebugStop();
                    }
#ifdef PZDEBUG
                    if(lagrangeCandidate == gelsideflux)
                    {
                        DebugStop();
                    }
#endif
                }
                {
                    TPZCompElSide celflux = lagrangeCandidate.Reference();
                    TPZCompElSide pressure = secondLagrange.Reference();
                    if(!celflux || !pressure) DebugStop();
                    int64_t index;
                    if(posteriorSecondInterface.Element()->Reference()) DebugStop();
                    //TODO: Should we support more general interface classes?
                    new TPZMultiphysicsInterfaceElement(*mphys,posteriorSecondInterface.Element(),celflux,pressure);
#ifdef LOG4CXX
                    numcreated[posteriorSecondInterface.Element()->MaterialId()]++;
#endif
                }
            }
            {
                TPZCompElSide celflux = gelsideflux.Reference();
                TPZCompElSide pressure = secondLagrange.Reference();
                if(!celflux || !pressure) DebugStop();
                int64_t index;
#ifdef LOG4CXX
                numcreated[firstlagrange.Element()->MaterialId()]++;
#endif
                if(anteriorSecondInterface.Element()->Reference()) DebugStop();
                //TODO: Should we support more general interface classes?
                new TPZMultiphysicsInterfaceElement(*mphys,anteriorSecondInterface.Element(),celflux,pressure);
            }
        }
    }
#ifdef LOG4CXX
    if(logger->isDebugEnabled())
    {
        std::stringstream sout;
        sout << __PRETTY_FUNCTION__ << "Number of computational interface elements created by material id\n";
        for(auto it : numcreated) sout << "Material id " << it.first << " number of elements created " << it.second << std::endl;
        LOGPZ_DEBUG(logger, sout.str())
    }
#endif
}

TPZCompEl *TPZH1ApproxCreator::FindHDivNeighbouringElement(TPZCompEl *wrapcel)
{
    TPZGeoEl *gel = wrapcel->Reference();
    std::set<int> bcMatIds = GetBCMatIds();
    int nsides = gel->NSides();
    TPZGeoElSide gelside(gel,nsides-1);
    TPZStack<TPZCompElSide> celstack;
    gelside.EqualLevelCompElementList(celstack, 0, 0);
    int nelstack = celstack.size();
    int lagrangematid = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
    for (int st = 0; st<nelstack; st++) {
        TPZCompElSide celside = celstack[st];
        TPZCompEl *cel = celside.Element();
        TPZGeoEl *gelneigh = cel->Reference();
        int matid = gelneigh->MaterialId();
        if (matid == lagrangematid) {
            return cel;
        }
        if (fHybridizationData.fHybridizeBCLevel == 1 && bcMatIds.find(matid) != bcMatIds.end()) {
            return cel;
        }
    }
    TPZCompElSide cellarge = gelside.LowerLevelCompElementList2(0);
    if(!cellarge){
        gelside.Print(std::cout);
        cellarge = gelside.LowerLevelCompElementList2(0);
        DebugStop();
    }
    {
        TPZStack<TPZCompElSide> celstack;
        TPZGeoElSide gellarge = cellarge.Reference();
        if(gellarge.Element()->MaterialId() == lagrangematid)
        {
            return cellarge.Element();
        }
        gellarge.EqualLevelCompElementList(celstack, 0, 0);
        int nelst = celstack.size();
        for (int ist = 0; ist < nelst; ist++) {
            TPZCompElSide celside = celstack[ist];
            TPZGeoElSide gelside = celside.Reference();
            TPZGeoEl *candidate = gelside.Element();
            if(candidate->MaterialId() == lagrangematid)
            {
                return celside.Element();
            }
        }
    }
    return NULL;
}

TPZCompMesh *TPZH1ApproxCreator::CreateBoundaryHDivSpace()
{
    TPZCompMesh *hdivmesh = new TPZCompMesh(fGeoMesh);
    int nstate = 1;
    if(fProbType == ProblemType::EElastic) nstate = fGeoMesh->Dimension();
    //Inserting HDiv material
    int lagrangematid = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
    if (fHybridType!= HybridizationType::EStandard || fHybridType!= HybridizationType::EStandardSquared) {
        auto nullmat = new TPZNullMaterial(lagrangematid);
        nullmat->SetDimension(fGeoMesh->Dimension()-1);
        nullmat->SetNStateVariables(nstate);
        hdivmesh->InsertMaterialObject(nullmat);
    }
    else {
        DebugStop();
    }

    std::set<int> bcMatIds = GetBCMatIds();
    if(fHybridizationData.fHybridizeBCLevel == 1)
    {
        for (auto matid:bcMatIds) {
            auto nullmat = new TPZNullMaterial(matid);
            nullmat->SetDimension(fGeoMesh->Dimension()-1);
            nullmat->SetNStateVariables(nstate);
            hdivmesh->InsertMaterialObject(nullmat);
        }
    }

    int lagMult = 0;
    // This should be a data of Approx Creator
    hdivmesh->ApproxSpace().SetHDivFamily(HDivFamily::EHDivConstant);
    // hdivmesh->ApproxSpace().SetHDivFamily(HDivFamily::EHDivStandard);
    const bool semiDarcy = fProbType == ProblemType::EDarcy && fHybridType == HybridizationType::ESemiHybrid;
    if (semiDarcy) {
        hdivmesh->ApproxSpace().SetAllCreateFunctionsHDivDuplConnects(fGeoMesh->Dimension());
    } else {
        hdivmesh->ApproxSpace().SetAllCreateFunctionsHDiv(fGeoMesh->Dimension());
    }
    hdivmesh->ApproxSpace().CreateDisconnectedElements(true);
    hdivmesh->SetDefaultOrder(fDefaultPOrder);
    hdivmesh->AutoBuild();
    if (semiDarcy) {
        std::map<int64_t, int64_t> duplicated;
        auto activateBound = [&](auto *element) {
            if (!element) DebugStop();
            element->ActiveDuplConnects(duplicated);
        };
        auto activate = [&](TPZCompEl *element) {
            switch (element->Reference()->Type()) {
                case EOned:
                    activateBound(dynamic_cast<TPZCompElHDivDuplConnectsBound<pzshape::TPZShapeLinear> *>(element));
                    break;
                case ETriangle:
                    activateBound(dynamic_cast<TPZCompElHDivDuplConnectsBound<pzshape::TPZShapeTriang> *>(element));
                    break;
                case EQuadrilateral:
                    activateBound(dynamic_cast<TPZCompElHDivDuplConnectsBound<pzshape::TPZShapeQuad> *>(element));
                    break;
                default:
                    DebugStop();
            }
        };
        hdivmesh->LoadReferences();
        for (auto *element : hdivmesh->ElementVec()) {
            if (!element || element->Reference()->MaterialId() != lagrangematid) continue;
            TPZGeoElSide side(element->Reference());
            const auto paired = side.Neighbour().HasNeighbour(lagrangematid);
            if (!paired || side.Element()->Index() >= paired.Element()->Index()) continue;
            auto *neighbour = paired.Element()->Reference();
            if (!neighbour) DebugStop();
            activate(element);
            activate(neighbour);
            // The element basis already separates constant and zero-mean fluxes.
            neighbour->SetConnectIndex(1, element->ConnectIndex(1));
            if (!fShouldHybridizeLowOrderFluxes) {
                neighbour->SetConnectIndex(0, element->ConnectIndex(0));
            }
        }
        hdivmesh->InitializeBlock();
        hdivmesh->CleanUpUnconnectedNodes();
    }
    int64_t nconnects = hdivmesh->NConnects();
    for (int ic=0; ic<nconnects; ic++) {
        hdivmesh->ConnectVec()[ic].SetLagrangeMultiplier(lagMult);
    }
    return hdivmesh;
}

void TPZH1ApproxCreator::InsertL2MaterialObjects(TPZCompMesh * L2Mesh){

    int dim = fGeoMesh->Dimension();
    int nstate = 1;
    if(fProbType == ProblemType::EElastic) nstate = fGeoMesh->Dimension();
    auto insertMat = [nstate](int id,int dim, TPZCompMesh *cmesh){
        auto nullmat = new TPZNullMaterial(id);
        nullmat->SetDimension(dim);
        nullmat->SetNStateVariables(nstate);
        cmesh->InsertMaterialObject(nullmat);
    };
    if(fHybridType == HybridizationType::ENone){
        for (auto matpair:fMaterialVec) {
            auto *mat = matpair.second;
            L2Mesh->InsertMaterialObject(mat);
        }
    }
    else {
        std::set<int> volMatIds = GetVolumetricMatIds();

        for (auto matid:volMatIds) {
            insertMat(matid, dim, L2Mesh);
        }
        if ((fHybridizationData.fHybridizeBCLevel == 2) || (fHybridizationData.fHybridizeBCLevel == 0)) {
            std::set<int> bcMatIds = GetBCMatIds();
            for (auto matid:bcMatIds) {
                insertMat(matid, dim - 1, L2Mesh);
            }
        }
        if (fHybridType != HybridizationType::ENone) {
            insertMat(fHybridizationData.fWrapMatId, dim - 1, L2Mesh);
        }
        if (fHybridType == HybridizationType::EStandardSquared || fHybridType == HybridizationType::ESemiHybrid) {
          int secondlagrangematid = fHybridizationData.fLagrangeData[1].fLagrangeMatId;
            insertMat(secondlagrangematid, dim - 1, L2Mesh);
        }
    }
}

void TPZH1ApproxCreator::GroupAndCondenseElements(TPZMultiphysicsCompMesh *mcmesh){
    GroupElements(mcmesh);
    CondenseElements(mcmesh);
}

/// Select the formulation policy without changing the configured hybridization type.
void TPZH1ApproxCreator::GroupElements(TPZMultiphysicsCompMesh *mcmesh) {
    if (fHybridType == HybridizationType::ENone) {
        TPZVec<int64_t> groups(mcmesh->NElements(), -1);
        CreateElementGroups(mcmesh, groups);
        return;
    }
    const auto policy = (fHybridType == HybridizationType::EStandardSquared)
        ? GroupingPolicy::IncludeFirstLayerFlux : GroupingPolicy::VolumeConnects;
    GroupElementsWithPolicy(mcmesh, policy);
    if (fHybridType == HybridizationType::ESemiHybrid) {
        SHAddToGroups(mcmesh);
    }
}

void TPZH1ApproxCreator::GroupElementsWithPolicy(TPZMultiphysicsCompMesh *mcmesh,
                                                GroupingPolicy policy) {
    TPZVec<int64_t> groups;
    std::set<int> interfaces;
    if (policy == GroupingPolicy::IncludeFirstLayerFlux) {
        interfaces = {fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId,
                      fHybridizationData.fLagrangeData[0].fRightInterfaceMatId};
    }
    AssociateVolumeElements(mcmesh, groups, policy, interfaces);
    CreateElementGroups(mcmesh, groups);
}

void TPZH1ApproxCreator::CondenseElements(TPZMultiphysicsCompMesh *mcmesh) {
    CondensationOptions options;
    // Before low-order flux hybridization, semi-hybrid meshes retain their rigid-body modes.
    if (fHybridType == HybridizationType::EStandard ||
        (fHybridType == HybridizationType::ESemiHybrid && !fLowOrderFluxHybridized)) {
        options.protection = ConnectProtection::ExactLagrangeLevel;
        options.lagrangeLevel = EAvSol;
    }
    CondenseElementsWithOptions(mcmesh, options);
}

void TPZH1ApproxCreator::CondenseElementsWithOptions(TPZMultiphysicsCompMesh *mcmesh,
                                                   const CondensationOptions &options) {
    CondenseMeshElements(mcmesh, options);
    mcmesh->InitializeBlock();
    mcmesh->ComputeNodElCon();
}

void TPZH1ApproxCreator::AssociateElements(TPZCompMesh *cmesh, TPZVec<int64_t> &groups) {
    const auto policy = (fHybridType == HybridizationType::EStandardSquared ||
                         fHybridType == HybridizationType::ESemiHybrid)
        ? GroupingPolicy::IncludeFirstLayerFlux : GroupingPolicy::VolumeConnects;
    std::set<int> interfaces;
    if (policy == GroupingPolicy::IncludeFirstLayerFlux) {
        interfaces = {fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId,
                      fHybridizationData.fLagrangeData[0].fRightInterfaceMatId};
    }
    AssociateVolumeElements(cmesh, groups, policy, interfaces);
}

// ============================================================================
// Methods specific to semi-hybrid approximations.
// ============================================================================

void TPZH1ApproxCreator::SHAddGeoElements() {
  if(fHybridType != HybridizationType::ESemiHybrid) DebugStop();
    if(0) {
        std::cout << "Hybridization structure before hybrid square\n";
        for(auto &it : fHybridizationData.fInterfaces) {
            TPZHybridGeometry &hybridlarge = it.second;
            std::cout << "lag " << it.first << " left " << hybridlarge.fLeft << " right " << hybridlarge.fRight << std::endl;
        }
    }
#ifdef PZDEBUG
    std::set<int64_t> largeflux;
#endif


    HybridizationData hybridsq;
    int bchybridlevel = fHybridizationData.fHybridizeBCLevel;
    for(auto &it : fHybridizationData.fInterfaces) {
        TPZGeoEl *gelinterface = fGeoMesh->Element(it.first);
        TPZGeoEl *gelwrap = fGeoMesh->Element(it.second.fLeft);
        if(gelwrap->MaterialId() != fHybridizationData.fWrapMatId) DebugStop();
        TPZGeoElSide wrapside(gelwrap);

        bool hasLargeElementNeighbour = wrapside.HasLowerLevelNeighbour(fHybridizationData.fWrapMatId);
        TPZGeoElSide wrapneighbour = wrapside.Neighbour().HasNeighbour(fHybridizationData.fWrapMatId);
        TPZGeoElSide lagrangeneighbour = wrapside.HasNeighbour(fHybridizationData.fLagrangeData[0].fLagrangeMatId);
        bool haswrapNeighbour = (wrapneighbour != wrapside);
        bool hasbcNeighbour = wrapside.HasNeighbour(GetBCMatIds());
        bool isLargeElement = false;
        if(!haswrapNeighbour && !hasLargeElementNeighbour && !hasbcNeighbour) {
            // we are in the case where there is no wrap neighbour, no large element neighbour and no bc neighbour, so we are the large element and we need to create the second interface and second lagrange elements
            isLargeElement = true;
        }
        if(isLargeElement || hasLargeElementNeighbour) {
          // We dont implement semi hybridization
          std::cout << "Large element neighbour " << hasLargeElementNeighbour << " is large element " << isLargeElement << std::endl;
          std::cout << "Semi hybridization is not implemented\n";
          std::cout << "Element " << gelinterface->Index() << " interface material id " << gelinterface->MaterialId() << std::endl;
          DebugStop();
        }
        // find the element configuration :
        // - it is an equal level element
        // - it is a small element linked to a large element
        // - it is a large element
        if(hasbcNeighbour) {
          // we do not doubly hybridize boundary conditions
          // copy the TPZHybrid object
          TPZHybridGeometry bchybrid(it.second);
          hybridsq.AddHybrid(it.first,bchybrid);
          continue;
        }
        if(haswrapNeighbour) {
          TPZManVector<int64_t> geoelem(5,-1);
          geoelem[0] = gelwrap->Index();
          geoelem[1] = gelinterface->Index();
          int interfacematid = gelinterface->MaterialId();
          int secondinterfacematid = 0;
          // establish the second interface material id based on the first interface material id
          int leftinterfaceid = fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId;
          int rightinterfaceid = fHybridizationData.fLagrangeData[0].fRightInterfaceMatId;

          if(interfacematid == leftinterfaceid) {
            secondinterfacematid = fHybridizationData.fLagrangeData[1].fLeftInterfaceMatId;
          } else if(interfacematid == rightinterfaceid) {
            secondinterfacematid = fHybridizationData.fLagrangeData[1].fRightInterfaceMatId;
          } else {
            DebugStop();
          }
          if(interfacematid == leftinterfaceid) {
            // we are on the left interface, we need to create a lagrange element and use it as the lagrange neighbour
            int nsides = gelinterface->NSides();
            int LagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
            auto newflux = gelinterface->CreateBCGeoEl(nsides-1,LagrangeMatId);
            geoelem[2] = newflux->Index();
            lagrangeneighbour = TPZGeoElSide(newflux);
          } else {
            // if we are on the right, we use the existing lagrange element as the lagrange neighbour
              int64_t lagrangeindex = it.second.fRight;
              auto gel = fGeoMesh->Element(lagrangeindex);
              int lagrangematid = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
              if(gel->MaterialId() != lagrangematid) DebugStop();
              lagrangeneighbour = TPZGeoElSide(gel);
              if(!lagrangeneighbour) DebugStop();
              geoelem[2] = lagrangeneighbour.Element()->Index();
          }
          TPZHybridGeometry hybr1(geoelem[1],geoelem[0],geoelem[2]);
          /// we add the first hybrid element with the same interface id as the original one
          hybridsq.AddHybrid(geoelem[1],hybr1);
          continue;
        }
        if(hasLargeElementNeighbour) {
          /// this case is not implemented. Call DebugStop to avoid silent errors
          std::cout << "Large element neighbour " << hasLargeElementNeighbour << std::endl;
          std::cout << "Semi hybridization is not implemented\n";
          std::cout << "Element " << gelinterface->Index() << " interface material id " << gelinterface->MaterialId() << std::endl;
          DebugStop();
        }
    }
#ifdef PZDEBUG
    {
        // number of times an element appears in a position (only once)
        std::set<int64_t> asleft, asright, aslagrange;
        // number of times an element is referenced (max 2)
        std::map<int64_t,int> numref;
        int error = 0;
        for(auto &it : hybridsq.fInterfaces) {
            int64_t lag = it.first;
            int64_t left = it.second.fLeft;
            int64_t right = it.second.fRight;
            bool leftlarge = largeflux.find(left) != largeflux.end();
            bool rightlarge = largeflux.find(right) != largeflux.end();
            if(!leftlarge && asleft.find(left) != asleft.end()) {
                std::cout << "left " << left << " appears more than once\n";
                error++;
            }
            if(rightlarge && asright.find(right) != asright.end()) {
                TPZGeoEl *gel = fGeoMesh->Element(right);
                int matid = gel->MaterialId();
                int SecondLagrangeMatId = fHybridizationData.fLagrangeData[1].fLagrangeMatId;
                if(matid != SecondLagrangeMatId) {
                    std::cout << "right " << right << " appears more than once\n";
                    error++;
                }
            }
            if(aslagrange.find(lag) != aslagrange.end()) {
                std::cout << "lagrange " << lag << " appears more than once\n";
                error++;
            }
            asleft.insert(left);
            asright.insert(right);
            aslagrange.insert(lag);
            numref[left]++;
            numref[right]++;
            numref[lag]++;
        }
        for(auto &it : numref) {
            bool islarge = largeflux.find(it.first) != largeflux.end();
            if(!islarge && it.second > 2) {
                std::cout << "element " << it.first << " appears more than twice\n";
                error++;
            }
        }
        if(error > 0) {
            for(auto &it : hybridsq.fInterfaces) {
                TPZHybridGeometry &hybridlarge = it.second;
                std::cout << "lag " << it.first << " left " << hybridlarge.fLeft << " right " << hybridlarge.fRight << std::endl;
            }
            DebugStop();
        }
    }
#endif
#ifdef PZ_LOG
            static TPZLogger semiHybridLogger("TPZH1ApproxCreator");
            if(semiHybridLogger.isDebugEnabled())
            {
                std::stringstream out;
                for(auto &it : hybridsq.fInterfaces) {
                    TPZHybridGeometry &hybridlarge = it.second;
                    out << "lag " << it.first << " left " << hybridlarge.fLeft << " right " << hybridlarge.fRight << std::endl;
                }
                LOGPZ_DEBUG(semiHybridLogger, out.str())
            }
#endif
    fHybridizationData.fInterfaces = std::move(hybridsq.fInterfaces);
}

void TPZH1ApproxCreator::HybridizeDarcyLowOrderFluxes(TPZMultiphysicsCompMesh &mcmesh) {
    mcmesh.LoadReferences();
    const int fluxMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
    const int64_t nel = mcmesh.NElements();
    for (int64_t el = 0; el < nel; ++el) {
        auto *flux = mcmesh.Element(el);
        if (!flux || !flux->Reference() || flux->Reference()->MaterialId() != fluxMatId) continue;
        TPZGeoElSide side(flux->Reference());
        const auto paired = side.Neighbour().HasNeighbour(fluxMatId);
        if (!paired || side.Element()->Index() >= paired.Element()->Index()) continue;
        auto *neighbour = paired.Element()->Reference();
        if (!neighbour || flux->NConnects() != 2 || neighbour->NConnects() != 2) DebugStop();
        const int64_t multiplier = mcmesh.AllocateNewConnect(flux->Connect(0));
        mcmesh.ConnectVec()[multiplier].SetLagrangeMultiplier(EFlux);
        auto *left = new TPZAlgebraicInterface(mcmesh, nullptr);
        left->SetConnectIndex(0, flux->ConnectIndex(0));
        left->SetConnectIndex(1, multiplier);
        auto *right = new TPZAlgebraicInterface(mcmesh, nullptr);
        right->SetConnectIndex(0, neighbour->ConnectIndex(0));
        right->SetConnectIndex(1, multiplier);
        right->SetMultiplier(-1.);
    }
    mcmesh.ExpandSolution();
    mcmesh.ComputeNodElCon();
    mcmesh.CleanUpUnconnectedNodes();
}

void TPZH1ApproxCreator::SHAddToGroups(TPZMultiphysicsCompMesh *mcmesh) {
  // verify that the lagrange elements do not share connects.
  if (fProbType != ProblemType::EDarcy) {
    std::map<int64_t,int> connectcount;
    int64_t nel = mcmesh->NElements();
    for(int64_t el = 0; el < nel; el++) {
      TPZCompEl *cel = mcmesh->Element(el);
      if(!cel) continue;
      TPZGeoEl *gel = cel->Reference();
      if(!gel) continue;
      int LagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
      if(gel->MaterialId() == LagrangeMatId) {
        int nc = cel->NConnects();
        for(int i = 0; i < nc; i++) {
          int64_t connectindex = cel->ConnectIndex(i);
          connectcount[connectindex]++;
        }
      }
    }
    for(const auto &pair : connectcount) {
      if(pair.second > 1) {
        std::cout << "Error: connect " << pair.first << " is shared by " << pair.second << " lagrange elements\n";
        DebugStop();
      }
    }
  }
  // add the algebraic elements to the groups
  TPZVec<int64_t> connectTOgroup(mcmesh->NConnects(), -1);
  int64_t nel = mcmesh->NElements();
  for(int64_t el = 0; el < nel; el++) {
      TPZCompEl *cel = mcmesh->Element(el);
      if(!cel) continue;
      TPZElementGroup *group = dynamic_cast<TPZElementGroup *>(cel);
      if(group) {
        std::set<int64_t> groupconnects;
        group->BuildConnectList(groupconnects);
        for(auto i : groupconnects) {
              int64_t connectindex = i;
              if(connectTOgroup[connectindex] >= 0) {
                  connectTOgroup[connectindex] = -2; // mark as invalid.
              } else {
                  connectTOgroup[connectindex] = group->Index();
              }
          }
      }
  }
  if(fLowOrderFluxHybridized == false) {
    return;
  }
  // put the lagrange elements in the group to which they belong
  std::set<int> lagrangeids = this->GetBCMatIds();
  int LagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
  lagrangeids.insert(LagrangeMatId);
  for(int64_t el = 0; el<nel; el++) {
    TPZCompEl *cel = mcmesh->Element(el);
    if(!cel) continue;
    TPZGeoEl *gel = cel->Reference();
    if(!gel) continue;
    if(lagrangeids.find(gel->MaterialId()) != lagrangeids.end()) {
      int nc = cel->NConnects();
      int64_t groupindex = -1;
      for(int i = 0; i < nc; i++) {
        int64_t connectindex = cel->ConnectIndex(i);
        int64_t groupid = connectTOgroup[connectindex];
        if(groupid < 0) {
          if (fProbType == ProblemType::EDarcy) continue; // shared high-order flux
          std::cout << "Error: lagrange element " << cel->Index() << " has connect " << connectindex << " which does not belong to any group\n";
          DebugStop();
        }
        if(groupindex < 0) {
          groupindex = groupid;
        } else if(groupindex != groupid) {
          std::cout << "Error: lagrange element " << cel->Index() << " has connects belonging to different groups " << groupindex << " and " << groupid << std::endl;
          DebugStop();
        }
      }
      if(groupindex < 0) {
        std::cout << "Error: lagrange element " << cel->Index() << " has no connects belonging to any group\n";
        DebugStop();
      }
      TPZElementGroup *group = dynamic_cast<TPZElementGroup *>(mcmesh->Element(groupindex));
      if(!group) DebugStop();
      group->AddElement(cel);
    }
  }
  if(0)
  {
    mcmesh->ComputeNodElCon();
    std::ofstream out("cmesh_before_algebraic_group.txt");
    mcmesh->Print(out);
    out << "connect to group\n";
    for(size_t i = 0; i < connectTOgroup.size(); i++) {
      out << "connect " << i << " group " << connectTOgroup[i] << std::endl;
    }
  }
  for(int64_t el = 0; el < nel; el++) {
    TPZCompEl *cel = mcmesh->Element(el);
    if(!cel) continue;
    TPZAlgebraicInterface *alg = dynamic_cast<TPZAlgebraicInterface *>(cel);
    if(alg) {
      int64_t algGroupIndex = -1;
      int nc = alg->NConnects();
      for(int i = 0; i < nc; i++) {
        int64_t connectindex = alg->ConnectIndex(i);
        int64_t groupindex = connectTOgroup[connectindex];
        if(groupindex < 0) continue;
        if(algGroupIndex < 0) {
          algGroupIndex = groupindex;
        } else if(algGroupIndex != groupindex) {
          std::cout << "Error: algebraic element " << cel->Index() << " has connects in different groups " << algGroupIndex << " and " << groupindex << std::endl;
          DebugStop();
        }
      }
      if(algGroupIndex < 0) {
        std::cout << "Error: algebraic element " << cel->Index() << " has no connects in any group\n";
        for(int i = 0; i < nc; i++) {
          int64_t connectindex = alg->ConnectIndex(i);
          std::cout << "connect " << connectindex << " group " << connectTOgroup[connectindex] << std::endl;
        }
        DebugStop();
      }
      TPZElementGroup *group = dynamic_cast<TPZElementGroup *>(mcmesh->Element(algGroupIndex));
      if(!group) DebugStop();
      group->AddElement(cel);
    }
  }
  mcmesh->ComputeNodElCon();
  if(0)
   {
    std::ofstream out("cmesh_after_group.txt");
    mcmesh->Print(out);
  }
}
