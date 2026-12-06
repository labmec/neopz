#include "TPZH1ApproxCreator.h"
#include "TPZAlgebraicInterface.h"
#include "TPZBndCondT.h"
#include "TPZCompElHDivDuplConnectsBound.h"
#include "TPZGenGrid2D.h"
#include "TPZGenGrid3D.h"
#include "TPZLinearAnalysis.h"
#include "TPZMultiphysicsCompMesh.h"
#include "DarcyFlow/TPZHybridDarcyFlow.h"
#include "pzfstrmatrix.h"
#include "pzgeoelside.h"
#include "pzshapelinear.h"
#include "pzshapequad.h"
#include "pzstepsolver.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <cmath>
#include <map>
#include <memory>
#include <set>

namespace {
std::unique_ptr<TPZGeoMesh> Geometry(MMeshType topology) {
    if (topology == MMeshType::EHexahedral) {
        TPZGenGrid3D grid({0.,0.,0.}, {2.,1.,1.}, {2,1,1}, topology);
        grid.BuildVolumetricElements(1);
        return std::unique_ptr<TPZGeoMesh>(grid.BuildBoundaryElements(-1,-1,-1,-1,-1,-1));
    }
    auto geometry = std::make_unique<TPZGeoMesh>();
    TPZGenGrid2D grid({2,1}, {0.,0.}, {2.,1.});
    grid.SetElementType(topology);
    grid.Read(geometry.get(), 1);
    for (int side = 4; side < 8; ++side) grid.SetBC(geometry.get(), side, -1);
    return geometry;
}

struct DeleteMeshes {
    void operator()(TPZMultiphysicsCompMesh *mesh) const {
        const auto atomic = mesh->MeshVector();
        delete mesh;
        for (auto *part : atomic) delete part;
    }
};
using Mesh = std::unique_ptr<TPZMultiphysicsCompMesh, DeleteMeshes>;

Mesh Build(TPZH1ApproxCreator &creator, bool hybridizeLow, bool condensed) {
    const int dimension = creator.GeoMesh()->Dimension();
    creator.SetProbType(ProblemType::EDarcy);
    creator.SetHybridType(HybridizationType::ESemiHybrid);
    creator.SetDefaultOrder(1);
    creator.SetExtraInternalOrder(dimension);
    creator.SetRigidBodySpaces(true);
    creator.SetShouldCondense(condensed);
    creator.SetShouldHybridizeLowOrderFluxes(hybridizeLow);
    creator.SetHybridizeBoundary();
    auto *material = new TPZHybridDarcyFlow(1, dimension);
    material->SetConstantPermeability(1.);
    creator.InsertMaterialObject(material);
    TPZFMatrix<STATE> val1(1,1,0.);
    TPZManVector<STATE> val2(1,0.);
    auto *boundary = material->CreateBC(material, -1, 0, val1, val2);
    boundary->SetForcingFunctionBC([dimension](const TPZVec<REAL> &x, TPZVec<STATE> &u,
                                             TPZFMatrix<STATE> &gradient) {
        u.Resize(1);
        u[0] = 1.;
        gradient.Redim(dimension,1);
        for (int d = 0; d < dimension; ++d) {
            u[0] += (d+1)*x[d];
            gradient(d,0) = d+1;
        }
    }, 1);
    creator.InsertMaterialObject(boundary);
    return Mesh(creator.CreateApproximationSpace());
}

void RequireNoDependencies(TPZCompMesh &mesh) {
    for (int64_t connect = 0; connect < mesh.NConnects(); ++connect)
        REQUIRE_FALSE(mesh.ConnectVec()[connect].HasDependency());
}
}

TEST_CASE("Semi-hybrid H1 Darcy uses native split flux connects without restraints",
          "[h1][darcy][semihybrid]") {
    const auto topology = GENERATE(MMeshType::ETriangular, MMeshType::EQuadrilateral,
                                  MMeshType::EHexahedral);
    const bool hybridizeLow = GENERATE(false, true);
    CAPTURE(topology, hybridizeLow);
    auto geometry = Geometry(topology);
    TPZH1ApproxCreator creator(geometry.get());
    Mesh mesh = Build(creator, hybridizeLow, false);
    auto *fluxMesh = mesh->MeshVector()[0];
    RequireNoDependencies(*fluxMesh);
    RequireNoDependencies(*mesh);
    const int fluxId = creator.HybridData().fLagrangeData[0].fLagrangeMatId;
    std::map<int64_t,TPZCompEl *> traces;
    for (auto *trace : fluxMesh->ElementVec())
        if (trace && trace->Reference()) traces[trace->Reference()->Index()] = trace;

    int pairs = 0, boundaries = 0;
    for (const auto &entry : traces) {
        auto *trace = entry.second;
        for (int connect = 0; connect < trace->NConnects(); ++connect)
            REQUIRE(trace->Connect(connect).LagrangeMultiplier() == 0);
        if (geometry->Dimension() == 2)
            REQUIRE(dynamic_cast<TPZCompElHDivDuplConnectsBound<pzshape::TPZShapeLinear> *>(trace));
        else
            REQUIRE(dynamic_cast<TPZCompElHDivDuplConnectsBound<pzshape::TPZShapeQuad> *>(trace));
        auto *geo = trace->Reference();
        if (geo->MaterialId() == -1) {
            ++boundaries;
            REQUIRE(trace->NConnects() == 1);
            continue;
        }
        REQUIRE(geo->MaterialId() == fluxId);
        REQUIRE(trace->NConnects() == 2);
        REQUIRE(trace->Connect(0).NDof() == 1);
        REQUIRE(trace->Connect(1).NDof() > 0);
        TPZGeoElSide side(geo);
        const auto paired = side.Neighbour().HasNeighbour(fluxId);
        REQUIRE(paired);
        REQUIRE(paired != side);
        if (geo->Index() > paired.Element()->Index()) continue;
        ++pairs;
        auto *other = traces.at(paired.Element()->Index());
        REQUIRE(other->NConnects() == 2);
        REQUIRE(trace->ConnectIndex(1) == other->ConnectIndex(1));
        REQUIRE((trace->ConnectIndex(0) != other->ConnectIndex(0)) == hybridizeLow);
    }
    REQUIRE(pairs == (topology == MMeshType::ETriangular ? 3 : 1));
    REQUIRE(boundaries == (topology == MMeshType::EHexahedral ? 10 : 6));

    std::map<int64_t,std::pair<TPZAlgebraicInterface *,TPZAlgebraicInterface *>> interfaces;
    for (auto *element : mesh->ElementVec()) {
        auto *interface = dynamic_cast<TPZAlgebraicInterface *>(element);
        if (!interface) continue;
        REQUIRE(interface->Connect(0).NDof() == 1);
        REQUIRE(interface->Connect(1).NDof() == 1);
        REQUIRE(interface->Connect(0).LagrangeMultiplier() == 0);
        REQUIRE(interface->Connect(1).LagrangeMultiplier() == 1);
        auto &pair = interfaces[interface->ConnectIndex(1)];
        if (!pair.first) pair.first = interface;
        else {
            REQUIRE(pair.second == nullptr);
            pair.second = interface;
        }
    }
    REQUIRE(interfaces.size() == (hybridizeLow ? pairs : 0));
    for (const auto &entry : interfaces) {
        const auto &pair = entry.second;
        REQUIRE(pair.second != nullptr);
        REQUIRE(pair.first->ConnectIndex(0) != pair.second->ConnectIndex(0));
        REQUIRE(pair.first->Multiplier()*pair.second->Multiplier() == -1.);
    }
}

TEST_CASE("Semi-hybrid H1 Darcy reproduces affine pressure and flux",
          "[h1][darcy][semihybrid]") {
    const auto topology = GENERATE(MMeshType::ETriangular, MMeshType::EQuadrilateral,
                                  MMeshType::EHexahedral);
    const bool hybridizeLow = GENERATE(false, true);
    const bool condensed = GENERATE(false, true);
    CAPTURE(topology, hybridizeLow, condensed);
    auto geometry = Geometry(topology);
    TPZH1ApproxCreator creator(geometry.get());
    Mesh mesh = Build(creator, hybridizeLow, condensed);
    RequireNoDependencies(*mesh);
    const int nativeFluxId = creator.HybridData().fLagrangeData[0].fLagrangeMatId;
    std::set<int64_t> globalMultipliers;
    for (auto *outer : mesh->ElementVec()) {
        if (!outer) continue;
        TPZStack<TPZCompEl *> elements;
        outer->GetCompElList(elements);
        for (auto *element : elements) {
            auto *geo = element->Reference();
            if (geo && geo->MaterialId() == nativeFluxId)
                for (int connect = 0; connect < element->NConnects(); ++connect)
                    REQUIRE(element->Connect(connect).LagrangeMultiplier() == 0);
            auto *interface = dynamic_cast<TPZAlgebraicInterface *>(element);
            if (!interface) continue;
            REQUIRE(interface->Connect(0).LagrangeMultiplier() == 0);
            auto &multiplier = interface->Connect(1);
            REQUIRE(multiplier.LagrangeMultiplier() == 1);
            REQUIRE_FALSE(multiplier.IsCondensed());
            REQUIRE(multiplier.SequenceNumber() >= 0);
            REQUIRE(mesh->Block().Size(multiplier.SequenceNumber()) == 1);
            globalMultipliers.insert(interface->ConnectIndex(1));
        }
    }
    REQUIRE(globalMultipliers.size() == (hybridizeLow ? (topology == MMeshType::ETriangular ? 3 : 1) : 0));
    TPZLinearAnalysis analysis(mesh.get(), RenumType::ENone);
    TPZFStructMatrix<STATE> structure(mesh.get());
    analysis.SetStructuralMatrix(structure);
    TPZStepSolver<STATE> solver;
    solver.SetDirect(ELU);
    analysis.SetSolver(solver);
    analysis.Run();
    REQUIRE(std::isfinite(Norm(mesh->Solution())));

    int volumes = 0;
    const int dimension = geometry->Dimension();
    for (auto *outer : mesh->ElementVec()) {
        if (!outer) continue;
        TPZStack<TPZCompEl *> elements;
        outer->GetCompElList(elements);
        for (auto *element : elements) {
            auto *geo = element->Reference();
            if (!geo || geo->Dimension() != dimension || geo->MaterialId() != 1) continue;
            ++volumes;
            TPZManVector<REAL,3> point(dimension,0.), x(3,0.);
            geo->CenterPoint(geo->NSides()-1, point);
            geo->X(point, x);
            STATE exactPressure = 1.;
            for (int d = 0; d < dimension; ++d) exactPressure += (d+1)*x[d];
            const int pressureId = element->Material()->VariableIndex("Pressure");
            TPZManVector<STATE,3> pressure(element->Material()->NSolutionVariables(pressureId),0.);
            element->Solution(point, pressureId, pressure);
            REQUIRE(std::abs(pressure[0] - exactPressure) < 1.e-7);
            const int fluxId = element->Material()->VariableIndex("Flux");
            TPZManVector<STATE,3> flux(element->Material()->NSolutionVariables(fluxId),0.);
            element->Solution(point, fluxId, flux);
            REQUIRE(flux.size() >= dimension);
            for (int d = 0; d < dimension; ++d)
                REQUIRE(std::abs(flux[d] + (d+1)) < 1.e-7);
        }
    }
    REQUIRE(volumes == (topology == MMeshType::ETriangular ? 4 : 2));
}
