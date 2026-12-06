//
// Created by victor on 21/09/2022.
//

#include "TPZApproxCreator.h"
#include "TPZAlgebraicInterface.h"
#include "TPZBndCond.h"
#include "pzgeoelbc.h"
#include "TPZGeoElSidePartition.h"
#include "TPZNullMaterialCS.h"
#include "TPZMultiphysicsCompMesh.h"
#include "pzintel.h"
#include "TPZLagrangeMultiplierCS.h"
#include "pzlog.h"
#include "pzelementgroup.h"
#include "pzcondensedcompel.h"
#include "TPZCompMeshTools.h"

#ifdef PZ_LOG
static TPZLogger logger("TPZApproxCreator");
#endif

TPZApproxCreator::TPZApproxCreator(TPZGeoMesh *gmesh) : fGeoMesh(gmesh)
{
}

/**Insert a material object in the datastructure*/
int TPZApproxCreator::InsertMaterialObject(TPZMaterial *mat)
{
  if (!mat)
    DebugStop();
  const int matid = mat->Id();
  int nstate = mat->NStateVariables();
  SetNState(nstate);
  if (fMaterialVec.find(matid) != fMaterialVec.end())
    DebugStop();
  fMaterialVec.insert(std::make_pair(matid, mat));
  return (int)fMaterialVec.size();
}

int TPZApproxCreator::InsertMaterialObject(TPZBndCond *mat)
{
  return InsertMaterialObject(dynamic_cast<TPZMaterial *>(mat));
}

int TPZApproxCreator::ComputePeriferalMaterialIds(int base)
{

  //  This method computes the material ids for the wrap, interface and lagrange multiplier elements. The material ids are computed based on the maximum material id in the geometric mesh and the base provided by the user. The base is used to ensure that the material ids are unique and do not overlap with existing material ids in the geometric mesh.
  if (base < 10)
    base = 10;
  int max_matid = 0;
  int64_t nel = fGeoMesh->NElements();
  for (int64_t el = 0; el < nel; el++)
  {
    TPZGeoEl *gel = fGeoMesh->Element(el);
    if (!gel)
      continue;
    max_matid = std::max(max_matid, gel->MaterialId());
  }
  int remain = max_matid % base;
  int matid_base = max_matid - remain + base;
  return matid_base;
}

void TPZApproxCreator::ConfigureLagrangeData(HybridizationType hybrid)
{
  int numHybridizations = 0;
  switch (hybrid)
  {
  case HybridizationType::EStandard:
  case HybridizationType::ESemiHybrid:
    numHybridizations = 1;
    break;
  case HybridizationType::EStandardSquared:
    numHybridizations = 2;
    break;
  case HybridizationType::ENone:
    return;
  }

  int matidBase = ComputePeriferalMaterialIds();
  fHybridizationData.fWrapMatId =
      matidBase; // wrap matid is the base, interface and lagrange matids are computed based on the base
  matidBase += 10; // increment the base by 10 to ensure that the interface and lagrange matids are unique and do not overlap with existing material ids in the geometric mesh.
  fHybridizationData.fLagrangeData.Resize(numHybridizations);
  for (int i = 0; i < numHybridizations; ++i)
  {
    const int layerBase = matidBase + 10 * i;
    fHybridizationData.fLagrangeData[i].fLagrangeMatId = layerBase;
    fHybridizationData.fLagrangeData[i].fLeftInterfaceMatId = layerBase + 1;
    fHybridizationData.fLagrangeData[i].fRightInterfaceMatId = layerBase + 2;
  }
}

void TPZApproxCreator::AddHybridizationGeoElements()
{
  switch (fHybridType) {
    case HybridizationType::ENone:
      break;
    case HybridizationType::EStandard:
      AddFirstLayerHybridizationGeoElements();
      break;
    case HybridizationType::ESemiHybrid:
      if (fHybridizationData.fLagrangeData.size()) {
        AddFirstLayerHybridizationGeoElements();
      } else {
        AddFirstLayerWrapGeoElements();
      }
      break;
    case HybridizationType::EStandardSquared:
      AddFirstLayerHybridizationGeoElements();
      AddHybridSquareGeoElements();
      break;
    default:
      DebugStop();
      break;
  }
}

void TPZApproxCreator::AddFirstLayerHybridizationGeoElements()
{
  if (fHybridType == HybridizationType::ENone)
  {
    std::cout << "Hybridization type is none, this method should not be called\n";
    DebugStop();
  }
  if (fHybridizationData.fWrapMatId == -123456)
  {
    std::cout << "\nERROR! Please call TPZApproxCreator::ConfigureLagrangeData() before calling this method.\n";
    DebugStop();
  }

  AddFirstLayerWrapGeoElements();
  AddFirstLayerInterfaceGeoElements();
#ifdef PZDEBUG
  {
    //        std::ofstream out("gmesh.txt");
    //        fGeoMesh->Print(out);
  }
  // Check if neighborhood is correct
  CheckNeighborhoodHybridization();
#endif
}

void TPZApproxCreator::AddFirstLayerWrapGeoElements()
{
#ifdef PZ_LOG
  std::map<int, int> numcreated;
#endif
  // Create all wraps before interfaces so hanging sides see their neighbours.
  int64_t nel = fGeoMesh->NElements();
  int dim = fGeoMesh->Dimension();
  std::set<int> bcMatIds = GetBCMatIds();
  for (int64_t el = 0; el < nel; el++)
  {
    TPZGeoEl *gel = fGeoMesh->Element(el);
    if (!gel || gel->HasSubElement() || gel->Dimension() != dim)
      continue;
    int nsides = gel->NSides();
    int side = gel->FirstSide(dim - 1);
    // loop over the sides of dimension dim-1
    for (; side < nsides - 1; side++)
    {
      TPZGeoElSide gelside(gel, side);
      // we want to create side elements of type
      // first fMatWrapId
      TPZGeoElSide neighbour = gelside.Neighbour();
#ifdef PZDEBUG
      {
        int neighMatId = neighbour.Element()->MaterialId();
        if (neighMatId == fHybridizationData.fWrapMatId)
        {
          std::cout << __PRETTY_FUNCTION__ << " should be called only once!\n";
          DebugStop();
        }
      }
#endif
      // if there is a neighbour that is a boundary condition
      // do not create the wrap layers
      bool hasBCNeighbour = gelside.HasNeighbour(bcMatIds);
      if (hasBCNeighbour && fHybridizationData.fHybridizeBCLevel == 0)
      {
        // no interface will be created between the element and a flux space
        continue;
      }
      // create the wrap material id
      TPZGeoElBC(gelside, fHybridizationData.fWrapMatId);
#ifdef PZ_LOG
      numcreated[fHybridizationData.fWrapMatId]++;
#endif
#ifdef PZDEBUG
      neighbour = gelside.Neighbour();
      if (neighbour.Element()->MaterialId() != fHybridizationData.fWrapMatId)
      {
        DebugStop();
      }
#endif
    }
  }

#ifdef PZ_LOG
  if (logger.isDebugEnabled())
  {
    std::stringstream sout;
    sout << __PRETTY_FUNCTION__ << std::endl;
    for (auto it : numcreated)
    {
      sout << "Material id " << it.first << " number of elements created " << it.second << std::endl;
    }
    LOGPZ_DEBUG(logger, sout.str())
  }
#endif
}

void TPZApproxCreator::AddFirstLayerInterfaceGeoElements()
{
#ifdef PZ_LOG
  std::map<int, int> numcreated;
#endif
  // Include the wraps created by AddFirstLayerWrapGeoElements().
  int64_t nel = fGeoMesh->NElements();
  int dim = fGeoMesh->Dimension();
  std::set<int> bcMatIds = GetBCMatIds();
  for (int64_t el = 0; el < nel; el++)
  {
    TPZGeoEl *gel = fGeoMesh->Element(el);
    if (!gel || gel->HasSubElement() || gel->Dimension() != dim - 1)
      continue;
    int gelmatid = gel->MaterialId();
    if (gelmatid != fHybridizationData.fWrapMatId)
      continue;
    TPZGeoElSide gelside(gel);
    TPZGeoElSide neighbour = gelside.Neighbour();
    // if the neighbour is a boundary condition and no hybridization is applied
    // do not create the wrap layers
    int neighmat = neighbour.Element()->MaterialId();
    int leftinterface = fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId;
    int rightinterface = fHybridizationData.fLagrangeData[0].fRightInterfaceMatId;
    int lagrangemat = fHybridizationData.fLagrangeData[0].fLagrangeMatId;

    TPZGeoElSide hasLagrangeElement = gelside.HasNeighbour(lagrangemat);

    TPZGeoElSide hasLargeElementNeighbour = gelside.HasLowerLevelNeighbour(fHybridizationData.fWrapMatId);
    TPZGeoElSide wrapNeighbour = neighbour.HasNeighbour(fHybridizationData.fWrapMatId);
    // the haswrapneighbour is false
    // if on a boundary and if bc hybridization is 0
    // if there are smaller elements connected
    bool haswrapNeighbour = (wrapNeighbour != gelside);

    TPZGeoElSide hasbcNeighbour = gelside.HasNeighbour(bcMatIds);

    if (hasLargeElementNeighbour && haswrapNeighbour)
      DebugStop();

    if (haswrapNeighbour)
    { // neighbouring elements of the same level
      if (hasLagrangeElement)
      {
        // we create the interface geometric element (necessarily)
        TPZGeoElBC gbc(gelside, rightinterface);
        int64_t lagr_id = hasLagrangeElement.Element()->Index();
        int64_t wrap_id = el;
        int64_t int_id = gbc.CreatedElement()->Index();
        TPZHybridGeometry hybrid(int_id, wrap_id, lagr_id);
        AddHybridGeometry(int_id, hybrid);
#ifdef PZ_LOG
        numcreated[rightinterface]++;
#endif
      }
      else
      {
        TPZGeoElBC gbc(gelside, leftinterface);
        // we create the lagrange geometric element (necessarily)
        int lagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
        TPZGeoElBC gbcLagrange(gbc.CreatedElement(), lagrangeMatId);
        int64_t int_id = gbc.CreatedElement()->Index();
        int64_t wrap_id = gel->Index();
        int64_t lagr_id = gbcLagrange.CreatedElement()->Index();
        TPZHybridGeometry hybrid(int_id, wrap_id, lagr_id);
        AddHybridGeometry(int_id, hybrid);
#ifdef PZ_LOG
        numcreated[leftinterface]++;
        numcreated[lagrangeMatId]++;
#endif
      }
    }
    else
    { // it has no wrap neighbour
      // handling hanging sides
      if (hasLargeElementNeighbour)
      {
        // we create the lagrange geometric element (necessarily)
        // from small to large -> leftinterface
        if (hasLagrangeElement)
          DebugStop();
        int lagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
        TPZGeoElSide lagrange = hasLargeElementNeighbour.HasNeighbour(lagrangeMatId);
        if (!lagrange)
        {
          TPZGeoElBC gbcLagrange(hasLargeElementNeighbour, lagrangeMatId);
          lagrange = TPZGeoElSide(gbcLagrange.CreatedElement());
        }
        TPZGeoElBC gbc(gelside, leftinterface);
        int64_t lagr_id = lagrange.Element()->Index();
        int64_t int_id = gbc.CreatedElement()->Index();
        int64_t wrap_id = gel->Index();
        TPZHybridGeometry hybrid(int_id, wrap_id, lagr_id);
        AddHybridGeometry(int_id, hybrid);
#ifdef PZ_LOG
        numcreated[leftinterface]++;
#endif
      }
      else
      { // there is no wrap neighbour AND there is no large element -> I am the large element
        // large element -> rightinterface
        TPZGeoElBC gbc(gelside, rightinterface);
        int64_t int_id = gbc.CreatedElement()->Index();
        int64_t wrap_id = gel->Index();
        int lagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;

        // we create the lagrange geometric element if there is no boundary element as neighbour
        if (!hasbcNeighbour)
        { // if there is a BC element, it will act as lagrange element
          int64_t lagr_id = -1;
          if (hasLagrangeElement)
          {
            lagr_id = hasLagrangeElement.Element()->Index();
          }
          else
          {
            TPZGeoElBC gbcLagrange(gbc.CreatedElement(), lagrangeMatId);
            lagr_id = gbcLagrange.CreatedElement()->Index();
          }
          TPZHybridGeometry hybrid(int_id, wrap_id, lagr_id);
          AddHybridGeometry(int_id, hybrid);
        }
        else
        { // connected to a boundary element
          int64_t lagr_id = hasbcNeighbour.Element()->Index();
          TPZHybridGeometry hybrid(int_id, wrap_id, lagr_id);
          AddHybridGeometry(int_id, hybrid);
        }
#ifdef PZ_LOG
        numcreated[leftinterface]++;
        if (!hasbcNeighbour)
        {
          numcreated[lagrangeMatId]++;
        }
#endif
      }
    }
  }
#ifdef PZ_LOG
  if (logger.isDebugEnabled())
  {
    std::stringstream sout;
    sout << __PRETTY_FUNCTION__ << std::endl;
    for (auto it : numcreated)
    {
      sout << "Material id " << it.first << " number of elements created " << it.second << std::endl;
    }
    LOGPZ_DEBUG(logger, sout.str())
  }
#endif
}

void TPZApproxCreator::CheckNeighborhoodHybridization() const
{
  // this method is applied at the first hybridization level.
  if (fHybridizationData.fLagrangeData.size() < 1)
    DebugStop();
  int leftinterfaceMatid = fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId;
  int rightinterfaceMatid = fHybridizationData.fLagrangeData[0].fRightInterfaceMatId;
  int lagrangeMatid = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
  int wrapMatid = fHybridizationData.fWrapMatId;
  const int dim = fGeoMesh->Dimension();
  for (auto gel : fGeoMesh->ElementVec())
  {
    if (gel->Dimension() != dim || gel->HasSubElement())
      continue;

    const int firstFace = gel->FirstSide(dim - 1);
    for (int iside = firstFace; iside < gel->NSides() - 1; iside++)
    {
      // verify if the first neighbour is matwrap
      TPZGeoElSide gelside(gel, iside);
      if (!gelside.HasNeighbour(wrapMatid))
        continue;

      TPZGeoElSide gelsidewrap = gelside.Neighbour();
      TPZGeoEl *gelWrap = gelsidewrap.Element();
      if (gelWrap->MaterialId() != wrapMatid)
      {
        DebugStop(); // Wrap has to be the first neighbor
      }

      TPZGeoElSide neighwrap = gelsidewrap.HasNeighbour(wrapMatid);
      if (neighwrap == gelsidewrap)
        continue;

      // must have an interface element of same size
      TPZGeoEl *gelInter = gelside.Neighbour().Neighbour().Element();
      if (gelInter->MaterialId() != leftinterfaceMatid &&
          gelInter->MaterialId() != rightinterfaceMatid)
      {
        DebugStop(); // Wrap has to be the first neighbor
      }

      // Now check if the wrap is the correct first neighbor by checking if the wrap nodes are contained in the element itself
      std::set<int64_t> wrapNodes, geoNodes;
      const int gelWrapNSideNodes = gelWrap->NSideNodes(gelWrap->NSides() - 1),
                gelSideNSideNodes = gel->NSideNodes(iside);

      if (gelWrapNSideNodes != gelSideNSideNodes)
        DebugStop();

      for (int in = 0; in < gelWrap->NSideNodes(gelWrap->NSides() - 1); in++)
      {
        wrapNodes.insert(gelWrap->SideNodeIndex(gelWrap->NSides() - 1, in));
        geoNodes.insert(gel->SideNodeIndex(iside, in));
      }
      std::set<int> diffset;
      std::set_difference(wrapNodes.begin(), wrapNodes.end(), geoNodes.begin(), geoNodes.end(), inserter(diffset, diffset.begin()));

      if (diffset.size())
        DebugStop();
    }
  }
  //    std::cout << "\nElement index " << neighgel->Reference()->Index() << " matid " << neighgel->MaterialId();
}

void TPZApproxCreator::InsertWrapAndLagrangeMaterialObjects(TPZMultiphysicsCompMesh *mphys)
{
  int periphelDim = mphys->Dimension() - 1;
  int nstate = NState();
  auto Fwd = [](int matid, int dim, int nState, TPZMultiphysicsCompMesh *cmesh)
  {
    TPZMaterial *mat = cmesh->FindMaterial(matid);
    if (mat)
      return;
    auto nullmat = new TPZNullMaterialCS(matid);
    nullmat->SetDimension(dim);
    nullmat->SetNStateVariables(nState);
    cmesh->InsertMaterialObject(nullmat);
  };

  if (fHybridizationData.fLagrangeData.size() == 0)
    return;
  Fwd(fHybridizationData.fWrapMatId, periphelDim, nstate, mphys);
  for (int i = 0; i < fHybridizationData.fLagrangeData.size(); i++)
  {
    Fwd(fHybridizationData.fLagrangeData[i].fLagrangeMatId, periphelDim, nstate, mphys);
  }
}

void TPZApproxCreator::InsertInterfaceMaterialObjects(TPZMultiphysicsCompMesh *mphys)
{
  int nhybrid = fHybridizationData.fLagrangeData.size();
  for (int ihybrid = 0; ihybrid < nhybrid; ihybrid++)
  {
    int leftinterfaceMatId = fHybridizationData.fLagrangeData[ihybrid].fLeftInterfaceMatId;
    int leftmultiplier = fHybridizationData.fLagrangeData[ihybrid].fLeftMultiplier;
    int rightmultiplier = fHybridizationData.fLagrangeData[ihybrid].fRightMultiplier;
    int rightinterfaceMatId = fHybridizationData.fLagrangeData[ihybrid].fRightInterfaceMatId;
    int nstate = NState();
    int dim = fGeoMesh->Dimension() - 1;
    TPZLagrangeMultiplierCS<STATE> *leftinterface = new TPZLagrangeMultiplierCS<STATE>(leftinterfaceMatId, dim, nstate);
    leftinterface->SetMultiplier(leftmultiplier);
    mphys->InsertMaterialObject(leftinterface);
    TPZLagrangeMultiplierCS<STATE> *rightinterface = new TPZLagrangeMultiplierCS<STATE>(rightinterfaceMatId, dim, nstate);
    rightinterface->SetMultiplier(rightmultiplier);
    mphys->InsertMaterialObject(rightinterface);
  }
}

std::set<int> TPZApproxCreator::GetBCMatIds()
{
  std::set<int> bcMatIdsVec;
  for (std::pair<int, TPZMaterial *> mat : fMaterialVec)
  {
    TPZBndCond *bcmat = dynamic_cast<TPZBndCond *>(mat.second);
    if (bcmat)
    {
      bcMatIdsVec.insert(mat.first);
    }
  }
  return bcMatIdsVec;
}

std::set<int> TPZApproxCreator::GetBCMatIds(int bctype)
{
  std::set<int> bcMatIdsVec;
  for (std::pair<int, TPZMaterial *> mat : fMaterialVec)
  {
    TPZBndCond *bcmat = dynamic_cast<TPZBndCond *>(mat.second);
    if (bcmat && bcmat->Type() == bctype)
    {
      bcMatIdsVec.insert(mat.first);
    }
  }
  return bcMatIdsVec;
}


std::set<int> TPZApproxCreator::GetVolumetricMatIds()
{
  const int domaindim = fGeoMesh->Dimension();
  std::set<int> volumeMatIds;
  for (std::pair<int, TPZMaterial *> mat : fMaterialVec)
  {
    const int matdim = mat.second->Dimension();
    TPZBndCond *bcmat = dynamic_cast<TPZBndCond *>(mat.second);
    if (!bcmat && domaindim == matdim)
    {
      volumeMatIds.insert(mat.first);
    }
  }
  return volumeMatIds;
}

void TPZApproxCreator::HybridizationData::Print(std::ostream &out) const
{
  out << "peripheralMatids:\n";
  out << "\tfWrapMatId = " << fWrapMatId << "\n";
  out << "\tfLagrangeData.size() = " << fLagrangeData.size() << "\n";
  for (int i = 0; i < fLagrangeData.size(); i++)
  {
    out << "\t\tLagrangeData[" << i << "]:\n";
    out << "\t\t\tfLeftInterfaceMatId = " << fLagrangeData[i].fLeftInterfaceMatId << "\n";
    out << "\t\t\tfRightInterfaceMatId = " << fLagrangeData[i].fRightInterfaceMatId << "\n";
    out << "\t\t\tfLagrangeMatId = " << fLagrangeData[i].fLagrangeMatId << "\n";
    out << "\t\t\tfLeftMultiplier = " << fLagrangeData[i].fLeftMultiplier << "\n";
    out << "\t\t\tfRightMultiplier = " << fLagrangeData[i].fRightMultiplier << "\n";
  }
  out << "\tfHybridizeBCLevel = " << fHybridizeBCLevel << "\n";
  out << "\tfInterfaces:\n";
  for (auto &it : fInterfaces)
  {
    out << "\t\tinterface " << it.first << ": (lagrange=" << it.second.fLagrange << ", left=" << it.second.fLeft << ", right=" << it.second.fRight << ")\n";
  }
}

void TPZApproxCreator::Print(std::ostream &ofs)
{
  std::stringstream ss;
  ss << "\n";
  int numStars = 70;
  for (int istar = 0; istar < numStars; istar++)
    ss << "*";
  ss << "\n";

  std::string hybridization = [](HybridizationType hybtype)
  {
    switch (hybtype)
    {
    case HybridizationType::ENone:
      return "ENone";
    case HybridizationType::EStandard:
      return "EStandard";
    case HybridizationType::EStandardSquared:
      return "EStandardSquared";
    case HybridizationType::ESemiHybrid:
      return "ESemiHybrid";
    default:
      DebugStop();
      return "garbage"; // avoids compiler warning on gcc
    }
  }(this->fHybridType);

  std::string problem = [](ProblemType probtype)
  {
    switch (probtype)
    {
    case ProblemType::ENone:
      return "ENone";
    case ProblemType::EElastic:
      return "EElastic";
    case ProblemType::EDarcy:
      return "EDarcy";
    case ProblemType::EStokes:
      return "EStokes";
    default:
      DebugStop();
      return "garbage"; // avoids compiler warning on gcc
    }
  }(this->fProbType);

  ss << __PRETTY_FUNCTION__ << "\nApproximation space creation set up:\n\n";
  ss << "fHybridType:\t" << hybridization << "fProbType:\t" << problem;
  ss << "\nExtra Internal Pressure Order: " << fExtraInternalPOrder;
  ss << "\nDefault Pressure Order:\t" << fDefaultPOrder;
  if (this->fHybridType != HybridizationType::ENone)
  {
    ss << "\nfHybridizeBCLevel: " << fHybridizationData.fHybridizeBCLevel;
  }
  ss << "\nfShouldCondense:\t" << fShouldCondense;
  ss << "\nfIsRBSpaces" << fIsRBSpaces;
  ss << "\n\nmatids:\n\t{";
  for (auto it : fMaterialVec)
  {
    ss << it.first << ", ";
  }
  ss.seekp(-2, ss.cur); // return stringstream head by two positions, as consequence, this data will be erased.
  ss << "}\n";

  ss.seekp(-2, ss.cur); // return stringstream head by two positions, as consequence, this data will be erased.
  ss << "}\n";

  if (this->fHybridType == HybridizationType::EStandard || (this->fHybridType == HybridizationType::EStandardSquared || this->fHybridType == HybridizationType::ESemiHybrid))
  {
    fHybridizationData.Print(ss);
  }

  for (int istar = 0; istar < numStars; istar++)
    ss << "*";
  ss << "\n";

  ofs << ss.str();
}

void TPZApproxCreator::ChangeInternalOrder(TPZCompMesh *cmesh, int pOrder) const
{

  int64_t nel = cmesh->NElements();
  for (int64_t el = 0; el < nel; el++)
  {
    TPZCompEl *cel = cmesh->Element(el);
    if (!cel)
      continue;

    TPZGeoEl *gel = cel->Reference();
    if (gel->Dimension() != cmesh->Dimension())
    { // Only elements with the same dimension of the mesh
      continue;
    }
    int nc = cel->NConnects();
    // Gets the volumetric connect
    int64_t conIndex = cel->ConnectIndex(nc - 1);
    TPZInterpolatedElement *intel = dynamic_cast<TPZInterpolatedElement *>(cel);
    if (!intel)
      DebugStop();

    TPZConnect &c = cmesh->ConnectVec()[conIndex];
    int64_t index;
    // Sets the new connect order
    c.SetOrder(pOrder, index);

    // Gets connect information to update block size (stiffness matrix data structure)
    int64_t seqnum = c.SequenceNumber();
    int nvar = 1;
    TPZMaterial *mat = cel->Material();
    if (mat)
      nvar = mat->NStateVariables();
    int nshape = intel->NConnectShapeF(nc - 1, pOrder);
    c.SetNShape(nshape);
    // c.SetNState(nvar);
    cmesh->Block().Set(seqnum, nvar * nshape);

    cel->SetIntegrationRule(2 * pOrder);
  }
  cmesh->InitializeBlock();
}

void TPZApproxCreator::SetMeshElementType()
{

  MElementType firstElement;
  const int dim = fGeoMesh->Dimension();
  bool isfirst = true;
  bool isDiffElMesh = false;

  for (int iEl = 0; iEl < fGeoMesh->NElements(); iEl++)
  {

    TPZGeoEl *gel = fGeoMesh->ElementVec()[iEl];
    if (!gel)
      continue;
    if (gel->Dimension() != dim)
      continue;

    if (isfirst)
    {
      firstElement = gel->Type();
      isfirst = false;
    }
    else
    {
      if (firstElement != gel->Type())
      {
        isDiffElMesh = true;
        if (fExtraInternalPOrder != 0)
        {
          std::cout << "Error! Please implemet extra internal order for different element types" << std::endl;
          DebugStop();
        };
      }
    }
  }

  if (!isDiffElMesh)
  {
    fElementType = firstElement;
  }
}

/// Add a hybrid geometric configuration
void TPZApproxCreator::AddHybridGeometry(int64_t interface_id, TPZHybridGeometry &hybrid, bool check_duplicate)
{
  fHybridizationData.AddHybrid(interface_id, hybrid, check_duplicate);
}

/// Add a hybrid geometric configuration
void TPZApproxCreator::HybridizationData::AddHybrid(int64_t interface_id, TPZHybridGeometry &hybrid,
                                                  bool check_duplicate)
{
#ifdef PZDEBUG
  if (check_duplicate && fInterfaces.find(interface_id) != fInterfaces.end())
  {
    DebugStop();
  }
#endif
  fInterfaces[interface_id] = hybrid;
}

/// compute the lagrange multiplier coeficients as a function of the problem type and hybridization
void TPZApproxCreator::HybridizationData::SetProblemHybridH1(ProblemType prob, HybridizationType hybrid)
{
  
  if (prob == ProblemType::ENone || hybrid == HybridizationType::ENone)
    return;
  if (prob == ProblemType::EDarcy)
  {
    if (fLagrangeData.size() >= 1)
    {
      fLagrangeData[0].fLeftMultiplier = 1;
      fLagrangeData[0].fRightMultiplier = 1;
    }
    if (fLagrangeData.size() >= 2)
    {
      fLagrangeData[1].fLeftMultiplier = 1.;
      fLagrangeData[1].fRightMultiplier = -1.;
    }
  } else if (prob == ProblemType::EElastic)
  {
    if(fLagrangeData.size() >= 1) {
      fLagrangeData[0].fLeftMultiplier = -1.;
      fLagrangeData[0].fRightMultiplier = -1.;
    }
    if(fLagrangeData.size() >= 2) {
      fLagrangeData[1].fLeftMultiplier = -1.;
      fLagrangeData[1].fRightMultiplier = 1.;
    }
  } else {
    DebugStop();
  }
}

// the right interface is created next to a large element
/// Add geometric elements to represent squared hybridization
void TPZApproxCreator::AddHybridSquareGeoElements()
{
  if (fHybridType != HybridizationType::EStandardSquared)
    DebugStop();
  if (fHybridizationData.fLagrangeData.size() != 2)
    DebugStop();
  int lagrangeMatId = fHybridizationData.fLagrangeData[0].fLagrangeMatId;
  int secondlagrangeMatId = fHybridizationData.fLagrangeData[1].fLagrangeMatId;
  int leftinterfaceMatId = fHybridizationData.fLagrangeData[0].fLeftInterfaceMatId;
  int rightinterfaceMatId = fHybridizationData.fLagrangeData[0].fRightInterfaceMatId;
  int secondleftinterfaceMatId = fHybridizationData.fLagrangeData[1].fLeftInterfaceMatId;
  int secondrightinterfaceMatId = fHybridizationData.fLagrangeData[1].fRightInterfaceMatId;
  if (0)
  {
    std::cout << "Hybridization structure before hybrid square\n";
    for (auto &it : fHybridizationData.fInterfaces)
    {
      TPZHybridGeometry &hybridlarge = it.second;
      std::cout << "lag " << it.first << " left " << hybridlarge.fLeft << " right " << hybridlarge.fRight << std::endl;
    }
  }
#ifdef PZDEBUG
  std::set<int64_t> largeflux;
#endif

  HybridizationData hybridsq;
  int bchybridlevel = fHybridizationData.fHybridizeBCLevel;
  for (auto &it : fHybridizationData.fInterfaces)
  {
    TPZGeoEl *gelinterface = fGeoMesh->Element(it.first);
    TPZGeoEl *gelwrap = fGeoMesh->Element(it.second.fLeft);
    if (gelwrap->MaterialId() != fHybridizationData.fWrapMatId)
      DebugStop();
    TPZGeoElSide wrapside(gelwrap);

    bool hasLargeElementNeighbour = wrapside.HasLowerLevelNeighbour(fHybridizationData.fWrapMatId);
    TPZGeoElSide wrapneighbour = wrapside.Neighbour().HasNeighbour(fHybridizationData.fWrapMatId);
    TPZGeoElSide lagrangeneighbour = wrapside.HasNeighbour(lagrangeMatId);
    bool haswrapNeighbour = (wrapneighbour != wrapside);
    bool hasbcNeighbour = wrapside.HasNeighbour(GetBCMatIds());
    bool isLargeElement = false;
    if (!haswrapNeighbour && !hasLargeElementNeighbour && !hasbcNeighbour)
    {
      // we are in the case where there is no wrap neighbour, no large element neighbour and no bc neighbour, so we are the large element and we need to create the second interface and second lagrange elements
      isLargeElement = true;
    }
    // find the element configuration :
    // - it is an equal level element
    // - it is a small element linked to a large element
    // - it is a large element
    if (isLargeElement)
    {
      // copy the TPZHybrid object
      TPZHybridGeometry hybridlarge = (it.second);
      hybridsq.AddHybrid(it.first, hybridlarge);
#ifdef PZDEBUG
      largeflux.insert(it.second.fRight);
#endif
      continue;
    }
    if (hasbcNeighbour)
    {
      // we do not doubly hybridize boundary conditions
      // copy the TPZHybrid object
      TPZHybridGeometry bchybrid(it.second);
      hybridsq.AddHybrid(it.first, bchybrid);
      continue;
    }
    if (haswrapNeighbour)
    {
      TPZManVector<int64_t> geoelem(5, -1);
      geoelem[0] = gelwrap->Index();
      geoelem[1] = gelinterface->Index();
      int interfacematid = gelinterface->MaterialId();
      int secondinterfacematid = 0;
      if (interfacematid == leftinterfaceMatId)
      {
        secondinterfacematid = secondleftinterfaceMatId;
      }
      else if (interfacematid == rightinterfaceMatId)
      {
        secondinterfacematid = secondrightinterfaceMatId;
      }
      else
      {
        DebugStop();
      }
      if (interfacematid == leftinterfaceMatId)
      {
        int nsides = gelinterface->NSides();
        auto newflux = gelinterface->CreateBCGeoEl(nsides - 1, lagrangeMatId);
        geoelem[2] = newflux->Index();
        lagrangeneighbour = TPZGeoElSide(newflux);
      }
      else
      {
        int64_t lagrangeindex = it.second.fRight;
        auto gel = fGeoMesh->Element(lagrangeindex);
        if (gel->MaterialId() != lagrangeMatId)
          DebugStop();
        lagrangeneighbour = TPZGeoElSide(gel);
        if (!lagrangeneighbour)
          DebugStop();
        geoelem[2] = lagrangeneighbour.Element()->Index();
      }
      {
        TPZGeoElBC gbc(lagrangeneighbour, secondinterfacematid);
        geoelem[3] = gbc.CreatedElement()->Index();
      }
      // we need to create a new interface element
      // create a secondlagrange if it doesnt exist
      TPZGeoElSide secondlagrange = wrapside.HasNeighbour(secondlagrangeMatId);
      if (!secondlagrange)
      {
        TPZGeoEl *gelinterface = fGeoMesh->Element(geoelem[3]);
        TPZGeoElSide gelint(gelinterface);
        int nsides = gelinterface->NSides();
        secondlagrange = TPZGeoElSide(gelinterface->CreateBCGeoEl(nsides - 1, secondlagrangeMatId));
        geoelem[4] = secondlagrange.Element()->Index();
      }
      else
      {
        geoelem[4] = secondlagrange.Element()->Index();
      }
      TPZHybridGeometry hybr1(geoelem[1], geoelem[0], geoelem[2]);
      TPZHybridGeometry hybr2(geoelem[3], geoelem[2], geoelem[4]);
      hybridsq.AddHybrid(geoelem[1], hybr1);
      hybridsq.AddHybrid(geoelem[3], hybr2);
      // create a new lagrange element if a left interface
      // make a copy of the iterator
      // create a second TPZHybrid object
      // create a left/right second interface
      // the left element is the lagrange
      // the right element is the secondlagrange
      continue;
    }
    if (hasLargeElementNeighbour)
    {
      TPZManVector<int64_t, 7> geoelem(7, -1);
      geoelem[0] = it.second.fLeft;
      geoelem[1] = it.first;
      geoelem[6] = it.second.fRight;
      TPZGeoEl *gelinterface = fGeoMesh->Element(it.first);
      if (gelinterface->MaterialId() != leftinterfaceMatId)
      {
        DebugStop();
      }
      int nsides = gelinterface->NSides();
      TPZGeoElBC gbclagrange(gelinterface, nsides - 1, lagrangeMatId);
      geoelem[2] = gbclagrange.CreatedElement()->Index();
      TPZGeoElBC gbcsecinterface(gbclagrange, secondleftinterfaceMatId);
      geoelem[3] = gbcsecinterface.CreatedElement()->Index();
      TPZGeoElBC gbcsecondlagrange(gbcsecinterface, secondlagrangeMatId);
      geoelem[4] = gbcsecondlagrange.CreatedElement()->Index();
      TPZGeoElBC gbcsecondinterfacer(gbcsecondlagrange, secondrightinterfaceMatId);
      geoelem[5] = gbcsecondinterfacer.CreatedElement()->Index();
      //            std::cout << "geoelem " << geoelem << std::endl;
      TPZHybridGeometry h1(geoelem[1], geoelem[0], geoelem[2]);
      TPZHybridGeometry h2(geoelem[3], geoelem[2], geoelem[4]);
      TPZHybridGeometry h3(geoelem[5], geoelem[6], geoelem[4]);
      hybridsq.AddHybrid(geoelem[1], h1);
      hybridsq.AddHybrid(geoelem[3], h2);
      hybridsq.AddHybrid(geoelem[5], h3);
      continue;
    }
  }
#ifdef PZDEBUG
  {
    // number of times an element appears in a position (only once)
    std::set<int64_t> asleft, asright, aslagrange;
    // number of times an element is referenced (max 2)
    std::map<int64_t, int> numref;
    int error = 0;
    for (auto &it : hybridsq.fInterfaces)
    {
      int64_t lag = it.first;
      int64_t left = it.second.fLeft;
      int64_t right = it.second.fRight;
      bool leftlarge = largeflux.find(left) != largeflux.end();
      bool rightlarge = largeflux.find(right) != largeflux.end();
      if (!leftlarge && asleft.find(left) != asleft.end())
      {
        std::cout << "left " << left << " appears more than once\n";
        error++;
      }
      if (rightlarge && asright.find(right) != asright.end())
      {
        TPZGeoEl *gel = fGeoMesh->Element(right);
        int matid = gel->MaterialId();
        if (matid != secondlagrangeMatId)
        {
          std::cout << "right " << right << " appears more than once\n";
          error++;
        }
      }
      if (aslagrange.find(lag) != aslagrange.end())
      {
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
    for (auto &it : numref)
    {
      bool islarge = largeflux.find(it.first) != largeflux.end();
      if (!islarge && it.second > 2)
      {
        std::cout << "element " << it.first << " appears more than twice\n";
        error++;
      }
    }
    if (error > 0)
    {
      for (auto &it : hybridsq.fInterfaces)
      {
        TPZHybridGeometry &hybridlarge = it.second;
        std::cout << "lag " << it.first << " left " << hybridlarge.fLeft << " right " << hybridlarge.fRight << std::endl;
      }
      DebugStop();
    }
  }
#endif
#ifdef PZ_LOG
  if (logger.isDebugEnabled())
  {
    std::stringstream out;
    for (auto &it : hybridsq.fInterfaces)
    {
      TPZHybridGeometry &hybridlarge = it.second;
      out << "lag " << it.first << " left " << hybridlarge.fLeft << " right " << hybridlarge.fRight << std::endl;
    }
    LOGPZ_DEBUG(logger, out.str())
  }
#endif
  fHybridizationData.fInterfaces = hybridsq.fInterfaces;
}

/// compute the lagrange multiplier coeficients as a function of the problem type and hybridization
void TPZApproxCreator::HybridizationData::SetProblemHybridHDiv(ProblemType prob, HybridizationType hybrid)
{
  if (prob == ProblemType::ENone || hybrid == HybridizationType::ENone)
    return;
  if (prob == ProblemType::EDarcy)
  {
    if (hybrid == HybridizationType::EStandard)
    {
      fLagrangeData[0].fLeftMultiplier = 1;
      fLagrangeData[0].fRightMultiplier = 1;
    }
    else if (hybrid == HybridizationType::ESemiHybrid)
    {
      fLagrangeData[0].fLeftMultiplier = 1.;
      fLagrangeData[0].fRightMultiplier = -1.;
    }
    else
    {
      DebugStop();
    }
  }
  else if (prob == ProblemType::EElastic)
  {
    if (hybrid == HybridizationType::EStandard)
    {
      fLagrangeData[0].fLeftMultiplier = -1.;
      fLagrangeData[0].fRightMultiplier = -1.;
    }
    else if (hybrid == HybridizationType::ESemiHybrid && fLagrangeData.size() != 0)
    {
      fLagrangeData[0].fLeftMultiplier = -1.;
      fLagrangeData[0].fRightMultiplier = 1.;
    }
  }
  else
  {
    DebugStop();
  }
}

/// @brief compute the projection directions for a geometric element
// each direction is a line of the matrix
void TPZApproxCreator::ProjectionDirections(TPZGeoEl *gel, TPZFMatrix<REAL> &projdir)
{
  int geldim = gel->Dimension();
  TPZGeoElSide gelside(gel);
  projdir.Redim(geldim + 1, geldim + 1);
  TPZFNMatrix<9, REAL> axes(geldim, 3), jac(geldim, geldim), jacinv(geldim, geldim), gradx(3, geldim);
  TPZManVector<REAL, 3> center(geldim, 0.);
  gelside.CenterPoint(center);
  gel->GradX(center, gradx);
  REAL detjac;
  gel->Jacobian(gradx, jac, axes, detjac, jacinv);
  if (geldim == 1)
  {
    // first line is in the direction of the normal
    projdir(0, 0) = axes(0, 1);
    projdir(0, 1) = -axes(0, 0);
    // second line is in the direction of the axes
    projdir(1, 0) = axes(0, 0);
    projdir(1, 1) = axes(0, 1);
  }
  else if (geldim == 2)
  {
    // the first direction is in the direction of the vector product of the axes
    DebugStop();
    // the second and third directions are the directions of the axes
    for (int i = 0; i < 3; i++)
    {
      projdir(1, i) = axes(0, i);
      projdir(2, i) = axes(1, i);
    }
  }
  // std::cout << "projection directions\n";
  // projdir.Print("projdir = ", std::cout, EMathematicaInput);
}

/// @brief Values of the functions onto which the boundary space will be _Projected
/// out : funcval (nxdim) vector values for each component (force, momentum, others)
void TPZApproxCreator::ProjectionValues(TPZVec<REAL> &xrelative, TPZFMatrix<REAL> &projdir, int ncorner, TPZFMatrix<REAL> &funcval)
{
  if (ncorner == 2)
  {
    int dim = 2;
    // project xrelative onto the tangential direction
    REAL relativeT = xrelative[0] * projdir(1, 0) + xrelative[1] * projdir(1, 1);
    for (int i = 0; i < 2; i++)
    {
      funcval(i, 0) = projdir(0, i);
      funcval(i, 1) = projdir(1, i);
    }
    // moment value
    funcval(0, 2) = -relativeT * projdir(1, 1);
    funcval(1, 2) = relativeT * projdir(1, 0);
    // function from the center out
    funcval(0, 3) = relativeT * projdir(1, 0);
    funcval(1, 3) = relativeT * projdir(1, 1);
  }
  else
  {
    std::cout << "Please implement me\n";
    DebugStop();
  }
  // funcval.Print("functionVal = ", std::cout, EMathematicaInput);
}

#include "pzvec_extras.h"
/// @brief compute the projection matrix
void TPZApproxCreator::ComputeProjectionMatrix(TPZInterpolationSpace *intel, TPZFMatrix<REAL> &projection)
{
  TPZGeoEl *gel = intel->Reference();
  TPZConnect &c = intel->Connect(0);
  int intorder = 2 * c.Order();
  TPZIntPoints *intrule = gel->CreateSideIntegrationRule(gel->NSides() - 1, intorder);
  projection.Zero();
  TPZGeoElSide gelside(gel);
  TPZManVector<REAL, 3> xcenter(3, 0.), xval(3, 0.);
  gelside.CenterX(xcenter);
  // std::cout << "x center " << xcenter << std::endl;
  int geldim = gel->Dimension();
  int meshdim = geldim + 1;
  int ncorner = gel->NCornerNodes();
  // compute the projection directons (2x2) or (3x3)
  TPZFNMatrix<9, REAL> projdir(geldim + 1, geldim + 1, 0.);
  ProjectionDirections(gel, projdir);
  TPZMaterialDataT<STATE> matdata;
  intel->InitMaterialData(matdata);
  int nshape = ncorner;
  // compute the L2 projection of the shape functions on forces and moments
  TPZFNMatrix<144, REAL> L2(ncorner * meshdim, ncorner * meshdim, 0.), funcval(meshdim, ncorner * meshdim), rhs(nshape * meshdim, nshape * meshdim, 0.);
  int np = intrule->NPoints();
  REAL weight;
  TPZManVector<REAL, 3> point(geldim);
  TPZFNMatrix<9, REAL> jac(geldim, geldim), jacinv(geldim, geldim), axes(geldim, 3), gradx(3, geldim);
  REAL detjac;
  for (int ip = 0; ip < np; ip++)
  {
    intrule->Point(ip, point, weight);
    intel->ComputeRequiredData(matdata, point);
    gel->X(point, xval);
    gel->GradX(point, gradx);
    gel->Jacobian(gradx, jac, axes, detjac, jacinv);
    xval = xval - xcenter;
    ProjectionValues(xval, projdir, ncorner, funcval);
    for (int ish = 0; ish < nshape; ish++)
    {
      for (int jsh = 0; jsh < nshape; jsh++)
      {
        for (int d = 0; d < meshdim; d++)
        {
          L2(ish * meshdim + d, jsh * meshdim + d) += matdata.phi(ish, 0) * matdata.phi(jsh, 0) * detjac * weight;
        }
      }
      for (int d = 0; d < meshdim; d++)
      {
        for (int f = 0; f < nshape * meshdim; f++)
        {
          rhs(ish * meshdim + d, f) += matdata.phi(ish, 0) * funcval(d, f) * detjac * weight;
        }
      }
    }
  }
  L2.SolveDirect(rhs, ECholesky);
  projection = rhs;
  delete intrule;
}

/// @brief compute the restraints of a connect for a geometric element
void TPZApproxCreator::RestraintConnect(TPZInterpolationSpace *intel, TPZMultiphysicsElement *mfcel, int64_t newind1, int64_t newind2)
{
  TPZConnect &c = mfcel->Connect(0);
  TPZCompMesh *mfmesh = mfcel->Mesh();
  TPZConnect &cnew1 = mfmesh->ConnectVec()[newind1];
  cnew1.SetLagrangeMultiplier(1);
  TPZConnect &cnew2 = mfmesh->ConnectVec()[newind2];
  TPZFNMatrix<36, STATE> projection(4, 4);
  ComputeProjectionMatrix(intel, projection);
  // projection.Print("proj = ", std::cout, EMathematicaInput);
  int ndof = c.NDof();
  TPZFNMatrix<64, STATE> rest(ndof, ndof, 0.);
  rest.Identity();

  for (int i = 0; i < 4; i++)
  {
    for (int j = 0; j < 4; j++)
    {
      rest(i, j) = projection(i, j);
    }
  }

  TPZFNMatrix<54, REAL> B(3, ndof), BRes(3, ndof), BRes2(3, ndof);
  ComputeBMatrix(intel, B);
  B.Multiply(rest, BRes);
  // B.Print("B =", std::cout, EMathematicaInput);
  // BRes.Print("BRes = ", std::cout, EMathematicaInput);
  TPZFNMatrix<36, REAL> rest2, rest3;
  ComputeOrthogonalizingR(BRes, rest2);
  BRes.Multiply(rest2, BRes2);
  // BRes2.Print("BRes2 = ", std::cout, EMathematicaInput);
  rest.Multiply(rest2, rest3);
  c.AddDependency(mfcel->ConnectIndex(0), newind2, rest3, 0, 3, ndof, ndof - 3);
  c.AddDependency(mfcel->ConnectIndex(0), newind1, rest3, 0, 0, ndof, 3);
}

/// @brief compute an equivalent B matrix
void TPZApproxCreator::ComputeBMatrix(TPZInterpolationSpace *intel, TPZFMatrix<STATE> &B)
{
  if (intel->NConnects() != 1)
    DebugStop();
  TPZConnect &c = intel->Connect(0);
  int order = c.Order();
  int nstate = c.NState();
  int nshape = c.NShape();
  int ndof = c.NDof();
  B.Redim(3, ndof);
  TPZGeoEl *gel = intel->Reference();
  int geldim = gel->Dimension();
  int dim = geldim + 1;
  if (geldim != 1)
  {
    std::cout << "Please implement me\n";
    DebugStop();
  }
  TPZGeoElSide gelside(gel);
  TPZManVector<REAL, 3> xcenter(3);
  gelside.CenterX(xcenter);
  TPZMaterialDataT<STATE> matdata;
  intel->InitMaterialData(matdata);
  TPZIntPoints *intrule = gelside.CreateIntegrationRule(2 * order);
  int np = intrule->NPoints();
  REAL weight, detjac;
  TPZFNMatrix<4, REAL> jac(geldim, geldim), jacinv(geldim, geldim), gradx(3, geldim), axes(geldim, 3);
  TPZManVector<REAL, 3> pos(geldim);
  for (int ip = 0; ip < np; ip++)
  {
    intrule->Point(ip, pos, weight);
    gel->GradX(pos, gradx);
    gel->Jacobian(gradx, jac, axes, detjac, jacinv);
    intel->ComputeRequiredData(matdata, pos);
    TPZManVector<REAL, 3> delx(dim);
    for (int d = 0; d < dim; d++)
      delx[d] = matdata.x[d] - xcenter[d];
    for (int ish = 0; ish < nshape; ish++)
    {
      for (int d = 0; d < dim; d++)
      {
        TPZManVector<REAL, 3> shapevec(dim, 0.);
        shapevec[d] = matdata.phi(ish);
        B(d, ish * dim + d) += matdata.phi(ish, 0) * weight * detjac;
        REAL mom = -delx[1] * shapevec[0] + delx[0] * shapevec[1];
        B(2, ish * dim + d) += weight * detjac * mom;
      }
    }
  }
  delete intrule;
}

/// @brief  compute orthogonalizing restraint
void TPZApproxCreator::ComputeOrthogonalizingR(TPZFMatrix<REAL> &B, TPZFMatrix<REAL> &Restraint)
{
  if (B.Rows() != 3)
    DebugStop();
  TPZFNMatrix<9, REAL> diag(3, 3);
  int64_t ncol = B.Cols();
  TPZFMatrix<REAL> b2(3, ncol - 3);
  B.GetSub(0, 3, 3, ncol - 3, b2);
  B.GetSub(0, 0, 3, 3, diag);
  diag.Solve_LU(&b2);
  b2 *= -1.;
  Restraint.Redim(ncol, ncol);
  Restraint.Identity();
  Restraint.PutSub(0, 3, b2);
}

void TPZApproxCreator::ComputeOrthogonalizingRestraints(
    TPZMultiphysicsCompMesh &mfmesh, CtoMFCel &fluxPairs,
    int64_t fluxMatId, SemiHybridSpace space)
{
  const bool hdiv = space == SemiHybridSpace::HDiv;
  fluxPairs.clear();
  mfmesh.LoadReferences();
  const int64_t nel = mfmesh.NElements();
  const int dim = mfmesh.Dimension();
  for (int64_t el = 0; el < nel; ++el) {
    TPZCompEl *cel = mfmesh.Element(el);
    if (!cel || !cel->Reference()) continue;
    TPZGeoEl *gel = cel->Reference();
    if (gel->MaterialId() != fluxMatId) continue;
    if (gel->Dimension() != dim - 1 || cel->NConnects() != 1) DebugStop();
    TPZConnect &connect = cel->Connect(0);
    if (connect.HasDependency()) continue;

    TPZGeoElSide side(gel);
    TPZGeoElSide pairedSide = side.Neighbour().HasNeighbour(fluxMatId);
    // Both formulations split interior trace pairs only. Boundary flux
    // connects retain their original basis.
    if (!pairedSide || pairedSide == side) continue;
    TPZCompEl *paired = pairedSide.Element()->Reference();
    if (!paired || paired->NConnects() != 1 || paired->Connect(0).HasDependency()) DebugStop();

    auto *multi = dynamic_cast<TPZMultiphysicsElement *>(cel);
    if (!multi) DebugStop();
    auto *trace = dynamic_cast<TPZInterpolationSpace *>(multi->Element(0));
    if (!trace) DebugStop();
    const int64_t low = mfmesh.AllocateNewConnect(connect);
    const int64_t high = mfmesh.AllocateNewConnect(connect);
    TPZConnect &lowConnect = mfmesh.ConnectVec()[low];
    TPZConnect &highConnect = mfmesh.ConnectVec()[high];
    lowConnect.SetNState(1);
    lowConnect.SetNShape(3);
    mfmesh.Block().Set(lowConnect.SequenceNumber(), 3);
    highConnect.SetNState(1);
    highConnect.SetNShape(connect.NDof() - 3);
    mfmesh.Block().Set(highConnect.SequenceNumber(), connect.NDof() - 3);
    RestraintConnect(trace, multi, low, high);

    for (TPZGeoElSide neighbour = side.Neighbour(); neighbour != side;
         neighbour = neighbour.Neighbour()) {
      if (!hdiv && neighbour != pairedSide) continue;
      TPZCompEl *neighbourCel = neighbour.Element()->Reference();
      if (!neighbourCel) continue;
      auto *neighbourMulti = dynamic_cast<TPZMultiphysicsElement *>(neighbourCel);
      if (!neighbourMulti) DebugStop();
      auto *neighbourFlux = dynamic_cast<TPZInterpolationSpace *>(neighbourMulti->Element(0));
      if (!neighbourFlux) DebugStop();
      const int local = hdiv ? neighbourFlux->SideConnectLocId(0, neighbour.Side()) : 0;
      if (local < 0) DebugStop();
      TPZConnect &neighbourConnect = neighbourMulti->Connect(local);
      if (neighbourConnect.NDof() != connect.NDof()) DebugStop();
      if (!neighbourConnect.HasDependency()) {
        // HDiv wraps share connects with their volume faces. Set the opposing
        // volume-side orientation before propagating the same restraint matrix.
        if (hdiv) neighbourFlux->SetSideOrient(neighbour.Side(), -1);
        CopyRestraintConnect(connect, neighbourConnect, 1.);
      }
    }
    fluxPairs[gel->Index()] = pairedSide.Element()->Index();
  }

  mfmesh.Block().Resequence();
  mfmesh.ExpandSolution();
  mfmesh.ComputeNodElCon();
  mfmesh.CleanUpUnconnectedNodes();
}

/// @brief Copy the restraint of a connect to another connect
//// Method related to the Semi hybridization.
void TPZApproxCreator::CopyRestraintConnect(TPZConnect &cfrom, TPZConnect &cto, REAL mult)
{
  int ndep = 0;
  for (TPZConnect::TPZDependBase *dep = cfrom.FirstDepend(); dep; dep = dep->fNext)
  {
    ndep++;
  }
  TPZManVector<TPZConnect::TPZDepend<STATE> *, 2> depvec(ndep);
  int i = 0;
  for (TPZConnect::TPZDependBase *dep = cfrom.FirstDepend(); dep; dep = dep->fNext, i++)
  {
    TPZConnect::TPZDepend<STATE> *depcast = dynamic_cast<TPZConnect::TPZDepend<STATE> *>(dep);
    if (!depcast)
      DebugStop();
    depvec[i] = depcast;
  }
  for (int i = 0; i < ndep; i++)
  {
    TPZConnect::TPZDepend<STATE> *dep = depvec[ndep - 1 - i];
    int64_t nr = dep->fDepMatrix.Rows();
    int64_t nc = dep->fDepMatrix.Cols();
      auto depmatrix = dep->fDepMatrix;
      if(mult != 1.) {
          depmatrix *= mult;
      }
    cto.AddDependency(cto.SequenceNumber(), dep->fDepConnectIndex, depmatrix, 0, 0, nr, nc);
  }
}

/// @brief hybridize the low order fluxes
void TPZApproxCreator::HybridizeLowOrderFluxes(TPZMultiphysicsCompMesh &mfmesh, CtoMFCel &eltoel)
{
  std::map<int64_t,int64_t> geltogel(eltoel);
  eltoel.clear();
  for(auto iter : geltogel) {
    int64_t locindex1(-1),locindex2(-1);
    int64_t gel1 = iter.first;
    int64_t gel2 = iter.second;
    if(gel2 < 0) DebugStop();
    TPZGeoMesh *gmesh = mfmesh.Reference();
    TPZCompEl *cel1 = gmesh->Element(gel1)->Reference();
    TPZCompEl *cel2 = gmesh->Element(gel2)->Reference();
    if(!cel1 || !cel2) DebugStop();
    if(cel1->NConnects() != 1 || cel2->NConnects() != 1) DebugStop();
    locindex1 = cel1->ConnectIndex(0);
    locindex2 = cel2->ConnectIndex(0);
    if(locindex1 < 0 || locindex2 < 0) DebugStop();
    TPZConnect &c1 = cel1->Connect(0);
    TPZConnect &c2 = cel2->Connect(0);
    if(!c1.HasDependency() || !c2.HasDependency()) DebugStop();
    TPZConnect::TPZDependBase *dep1 = c1.FirstDepend();
    TPZConnect::TPZDependBase *dep2 = c2.FirstDepend();
    if(!dep1 || !dep2) DebugStop();
    int64_t depindex1 = dep1->fDepConnectIndex;
    int64_t depindex2 = dep2->fDepConnectIndex;
    if(depindex1 != depindex2) DebugStop();
    TPZConnect &c = mfmesh.ConnectVec()[depindex1];
    int64_t newindex = mfmesh.AllocateNewConnect(c);
    dep2->fDepConnectIndex = newindex;
    depindex2 = newindex;
    int64_t disp_connectIndex = mfmesh.AllocateNewConnect(c);
    TPZConnect &cdisp = mfmesh.ConnectVec()[disp_connectIndex];
    // create two lagrange multiplier elements to link the hybridized flux to the two low order fluxes
    TPZAlgebraicInterface *lag1 = new TPZAlgebraicInterface(mfmesh, NULL);
    lag1->SetConnectIndex(0, depindex1);
    lag1->SetConnectIndex(1, disp_connectIndex);
      eltoel[cel1->Index()] = lag1->Index();
    TPZAlgebraicInterface *lag2 = new TPZAlgebraicInterface(mfmesh, NULL);
      eltoel[cel2->Index()] = lag2->Index();
    lag2->SetConnectIndex(0, depindex2);
    lag2->SetConnectIndex(1, disp_connectIndex);
    lag2->SetMultiplier(-1.);
  }
  mfmesh.ExpandSolution();
  mfmesh.ComputeNodElCon();
  mfmesh.CleanUpUnconnectedNodes();
}

void TPZApproxCreator::AssociateVolumeElements(TPZCompMesh *cmesh,
    TPZVec<int64_t> &elementgroup, GroupingPolicy policy,
    const std::set<int> &firstLayerInterfaceIds)
{
    elementgroup.Resize(cmesh->NElements(), -1);
    elementgroup.Fill(-1);
    TPZVec<int64_t> connectgroup(cmesh->NConnects(), -1);
    for (TPZCompEl *cel : cmesh->ElementVec()) {
        if (!cel || !cel->Reference() || cel->Reference()->Dimension() != cmesh->Dimension()) continue;
        elementgroup[cel->Index()] = cel->Index();
        TPZStack<int64_t> connects;
        cel->BuildConnectList(connects);
        for (auto index : connects) {
#ifdef PZDEBUG
            if (connectgroup[index] != -1) DebugStop();
#endif
            connectgroup[index] = cel->Index();
        }
    }
    const bool propagate = policy == GroupingPolicy::IncludeFirstLayerFlux;
    if (propagate && firstLayerInterfaceIds.empty()) DebugStop();
    const int passes = propagate ? 2 : 1;
    for (int pass = 0; pass < passes; pass++) {
        for (TPZCompEl *cel : cmesh->ElementVec()) {
            if (!cel || !cel->Reference()) continue;
            TPZStack<int64_t> connects;
            cel->BuildConnectList(connects);
            int64_t group = -1;
            for (auto index : connects) {
                if (connectgroup[index] == -1) continue;
                if (group != -1 && group != connectgroup[index]) DebugStop();
                group = connectgroup[index];
                elementgroup[cel->Index()] = group;
            }
            if (propagate && firstLayerInterfaceIds.count(cel->Reference()->MaterialId())) {
                for (auto index : connects) connectgroup[index] = group;
            }
        }
    }
}

void TPZApproxCreator::CreateElementGroups(TPZMultiphysicsCompMesh *cmesh,
    const TPZVec<int64_t> &elementgroup)
{
    if (cmesh->GetSolType() == ESolType::EComplex) DebugStop();
    const int64_t nel = elementgroup.size();
    if (nel != cmesh->NElements()) DebugStop();
    std::map<int64_t, TPZElementGroup *> groups;
    for (int64_t el = 0; el < nel; el++) {
        const int64_t group = elementgroup[el];
        if (group == -1) continue;
        if (group < 0 || !cmesh->Element(el)) DebugStop();
        auto &groupElement = groups[group];
        if (!groupElement) groupElement = new TPZElementGroup(*cmesh);
        groupElement->AddElement(cmesh->Element(el));
    }
}

void TPZApproxCreator::CondenseMeshElements(TPZMultiphysicsCompMesh *cmesh,
    const CondensationOptions &options)
{
    if (options.protection != ConnectProtection::None && options.lagrangeLevel < 0) DebugStop();
    if (options.target == CondensationTarget::IndividualElements &&
        options.protection != ConnectProtection::ExactLagrangeLevel) {
        // Preserve the established per-element protection and eligibility checks.
        const int level = options.protection == ConnectProtection::None ? -1 : options.lagrangeLevel;
        TPZCompMeshTools::CondenseElements(cmesh, level, options.keepMatrix);
        return;
    }
    const bool groups = options.target == CondensationTarget::ElementGroups;
    if (groups) {
        if (cmesh->GetSolType() == ESolType::EComplex) DebugStop();
        cmesh->ComputeNodElCon();
    }
    if (options.protection != ConnectProtection::None) {
        for (int64_t ic = 0; ic < cmesh->NConnects(); ic++) {
            TPZConnect &connect = cmesh->ConnectVec()[ic];
            const int level = connect.LagrangeMultiplier();
            const bool protect = options.protection == ConnectProtection::ExactLagrangeLevel
                ? level == options.lagrangeLevel : level >= options.lagrangeLevel;
            if (protect && (groups || connect.NElConnected() == 1)) connect.IncrementElConnected();
        }
    }
    if (!groups) {
        TPZCompMeshTools::CondenseElements(cmesh, -1, options.keepMatrix);
        return;
    }
    const int64_t nel = cmesh->NElements();
    for (int64_t el = 0; el < nel; el++) {
        auto *group = dynamic_cast<TPZElementGroup *>(cmesh->Element(el));
        if (group) {
            auto *condensed = new TPZCondensedCompElT<STATE>(group);
            condensed->SetKeepMatrix(options.keepMatrix);
        }
    }
}
