//
// Created by victor on 21/09/2022.
//

#ifndef PZ_TPZH1APPROXCREATOR_H_H
#define PZ_TPZH1APPROXCREATOR_H_H

#include "TPZEnumApproxFamily.h"
#include "TPZApproxCreator.h"
#include "pzgmesh.h"

/// @class TPZHDivApproxCreator
/// @brief Manages the construction of approximation spaces with HDiv spaces
class TPZH1ApproxCreator : public TPZApproxCreator
{
protected:

    /// Type of H1 family to be used. Currently only standard is available.
    H1Family fH1Fam = H1Family::EH1Standard;

    enum MLagrangeLevel {EL2,EFlux,EDistFlux,EDelayDec,EAvSol,EHybFlux};
    
public:

    /// Default constructor
    TPZH1ApproxCreator() = default;

    /// Constructor with gmesh
    TPZH1ApproxCreator(TPZGeoMesh * gmesh);

    /// Default destructor
    ~TPZH1ApproxCreator() = default;
    
    /// Set Hybridization type
    virtual void SetHybridType(HybridizationType hybrid) override {
        fHybridType = hybrid;
        // Semi-hybrid H1 needs two sets of material ids for its split flux geometry.
        ConfigureLagrangeData(hybrid == HybridizationType::ESemiHybrid ? HybridizationType::EStandardSquared : hybrid);
        fHybridizationData.SetProblemHybridH1(fProbType, fHybridType);
    }

    /// Get/Set Problem type
    virtual void SetProbType(ProblemType prob) override {
        fProbType = prob;
        ConfigureLagrangeData(fHybridType == HybridizationType::ESemiHybrid ? HybridizationType::EStandardSquared : fHybridType);
        fHybridizationData.SetProblemHybridH1(fProbType, fHybridType);
    }

    /// Driver function. Will create the atomic meshes (HDiv, L2, etc.) and an associated multiphysics mesh
    TPZMultiphysicsCompMesh *CreateApproximationSpace() override;
    
    /// Adjust the geometric mesh and create the vector of atomic meshes
    void CreateAtomicMeshes(TPZVec<TPZCompMesh *> &meshvec);

    /// Driver function. Will create the atomic meshes (HDiv, L2, etc.) and an associate multiphysics mesh
    TPZCompMesh *CreateClassicH1ApproximationSpace();
    
    /// Put elements in element groups
    virtual void GroupElements(TPZMultiphysicsCompMesh *mcmesh);
    
    /// Create condensed elements around group elements
    /// this method will adjust the connect count of DOF's that should not be condensed
    virtual void CondenseElements(TPZMultiphysicsCompMesh *mcmesh);

    /// Group and condense computational elements
    virtual void GroupAndCondenseElements(TPZMultiphysicsCompMesh *mcmesh) override;


protected:

    /// Build the hybrid geometry for the selected H1 formulation.
    void AddHybridizationGeoElements() override;

    /// Explicit execution hooks for specialized creators; neither changes fHybridType.
    void GroupElementsWithPolicy(TPZMultiphysicsCompMesh *mcmesh, GroupingPolicy policy);
    void CondenseElementsWithOptions(TPZMultiphysicsCompMesh *mcmesh,
                                    const CondensationOptions &options);

    /// Create boundary HDiv space/cmesh
    virtual TPZCompMesh *CreateBoundaryHDivSpace();

    /// Creates an L2 approximation space/cmesh
    virtual TPZCompMesh *CreateL2Space();

protected:

    /// Creates an constant approximation space/cmesh;
    /// The space has a different connect disposition from L2-spaces, easier to read for some users.
    virtual TPZCompMesh * CreateConstantSpace(const int &lagMult);

    /// Insert material objects into L2-mesh
    void InsertL2MaterialObjects(TPZCompMesh * L2Mesh);

    /// Create interface elements on hybridized spaces
    void AddInterfaceComputationalElementsBackup(TPZMultiphysicsCompMesh *mcmesh);

    /// Create interface elements on hybridized spaces
    void AddInterfaceComputationalElements(TPZMultiphysicsCompMesh *mcmesh);

    /// Find neighbouring flux element among equal and lower level computational elements.
    /// @param wrapcel is usually a wrap computational element.
    TPZCompEl *FindHDivNeighbouringElement(TPZCompEl *wrapcel);

    /// Builds the multiphysics mesh and its interfaces before condensation.
    /// @param meshvector vector of atomic meshes. For instance HDiv and L2 for Darcy problem
    TPZMultiphysicsCompMesh * CreateMultiphysicsSpace(TPZManVector<TPZCompMesh*> &meshvector);

    ///This method checks if the current configuration is valid
    void CheckSetupConsistency() override;

    /// Creates the rotation space for elasticity problems
    TPZCompMesh * CreateRotationSpace(){
        DebugStop();
        return nullptr;
    }

    /// Associate elements with a volumetric element in hybridized spaces;
    /// Groups volumetric, wrap and interface elements in standard hybridizations;
    /// Groups volumetric, wrap, interface, lagrange, second interface and bc elements belonging to HDiv spaces for squared hybridizations
    /// Is useless for non-hybridized meshes
    /// Does not (yet?) support semi hybridizations
    /// @param elementgroup maps some comp. elements to a certain volumetric element to be grouped up;
    void AssociateElements(TPZCompMesh *cmesh, TPZVec<int64_t> &elementgroup);

public:
    /// @name Semi-hybrid approximation
    /// Methods and options specific to semi-hybrid approximations.
    /// @{

    /// Disable low-order flux hybridization in semi-hybrid spaces to inspect the restraints.
    void SetShouldHybridizeLowOrderFluxes(bool value) { fShouldHybridizeLowOrderFluxes = value; }

protected:
    /// Split the paired boundary flux geometry for semi-hybridization.
    void SHAddGeoElements();

    /// Attach semi-hybrid flux and algebraic interface elements to existing groups.
    void SHAddToGroups(TPZMultiphysicsCompMesh *mcmesh);

    /// Couple the constant connects of native duplicated-connect Darcy traces.
    void HybridizeDarcyLowOrderFluxes(TPZMultiphysicsCompMesh &mcmesh);

    bool fShouldHybridizeLowOrderFluxes = true;

    /// True once the low-order fluxes of the current mesh have been hybridized.
    bool fLowOrderFluxHybridized = false;

    /// @}
};

#endif

