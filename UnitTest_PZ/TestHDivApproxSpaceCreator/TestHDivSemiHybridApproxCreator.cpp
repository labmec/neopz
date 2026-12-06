#include "TPZHDivApproxCreator.h"
#include "TPZAlgebraicInterface.h"
#include "TPZBndCondT.h"
#include "TPZGenGrid2D.h"
#include "TPZLinearAnalysis.h"
#include "TPZMultiphysicsCompMesh.h"
#include "Elasticity/TPZMixedElasticityND.h"
#include "pzfstrmatrix.h"
#include "pzgeoelside.h"
#include "pzstepsolver.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <cmath>
#include <map>
#include <memory>
#include <string>

namespace {
std::unique_ptr<TPZGeoMesh> Geometry(bool triangles) {
    auto geometry = std::make_unique<TPZGeoMesh>();
    geometry->SetDimension(2);
    TPZGenGrid2D grid({2,1}, {0.,0.}, {2.,1.});
    grid.SetElementType(triangles ? MMeshType::ETriangular : MMeshType::EQuadrilateral);
    grid.Read(geometry.get(), 1);
    for (int side = 4; side < 8; ++side) grid.SetBC(geometry.get(), side, -1);
    return geometry;
}

void Configure(TPZHDivApproxCreator &creator, int order, bool condensed) {
    creator.SetProbType(ProblemType::EElastic);
    creator.SetHybridType(HybridizationType::ESemiHybrid);
    creator.SetHdivFamily(HDivFamily::EHDivStandard);
    creator.SetDefaultOrder(order);
    creator.SetShouldCondense(condensed);
    auto *material = new TPZMixedElasticityND(1, 1., 0., 0., 0., 1, 2);
    creator.InsertMaterialObject(material);
    TPZFMatrix<STATE> val1(2,2,0.);
    TPZManVector<STATE> val2(2,0.);
    auto *boundary = material->CreateBC(material, -1, 0, val1, val2);
    boundary->SetForcingFunctionBC([](const TPZVec<REAL> &x, TPZVec<STATE> &u,
                                    TPZFMatrix<STATE> &gradient) {
        u.Resize(2);
        u[0] = u[1] = x[0] + x[1];
        gradient.Redim(2,2);
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) gradient(i,j) = 1.;
    }, 1);
    creator.InsertMaterialObject(boundary);
}

struct DeleteMeshes {
    void operator()(TPZMultiphysicsCompMesh *mesh) const {
        const auto atomic = mesh->MeshVector();
        delete mesh;
        for (auto *part : atomic) delete part;
    }
};
using Mesh = std::unique_ptr<TPZMultiphysicsCompMesh, DeleteMeshes>;

// These tests use orders with distinct low/high block sizes, so the three
// force/moment DOFs can be identified independently of dependency ordering.
std::pair<int64_t,int64_t> FluxComponents(TPZCompEl &trace) {
    int64_t low = -1, high = -1;
    int dependencies = 0;
    for (auto *dependency = trace.Connect(0).FirstDepend(); dependency;
         dependency = dependency->fNext) {
        const int64_t index = dependency->fDepConnectIndex;
        const auto &connect = trace.Mesh()->ConnectVec()[index];
        if (connect.NDof() == 3) low = index;
        else high = index;
        ++dependencies;
    }
    REQUIRE(dependencies == 2);
    REQUIRE(low >= 0);
    REQUIRE(high >= 0);
    REQUIRE(trace.Mesh()->ConnectVec()[high].NDof() == trace.Connect(0).NDof() - 3);
    return {low,high};
}
}

TEST_CASE("HDiv semi-hybrid metadata follows problem type in either setter order",
          "[hdiv][semihybrid][setup]") {
    const bool hybridFirst = GENERATE(false, true);
    const auto initialProblem = GENERATE(ProblemType::EDarcy, ProblemType::EElastic);
    CAPTURE(hybridFirst, initialProblem);
    auto geometry = Geometry(false);
    TPZHDivApproxCreator creator(geometry.get());
    if (hybridFirst) {
        creator.SetHybridType(HybridizationType::ESemiHybrid);
        creator.SetProbType(initialProblem);
    } else {
        creator.SetProbType(initialProblem);
        creator.SetHybridType(HybridizationType::ESemiHybrid);
    }
    const int wrapId = creator.HybridData().fWrapMatId;
    REQUIRE(wrapId > 1);
    auto checkMetadata = [&](ProblemType problem) {
        REQUIRE(creator.ProbType() == problem);
        REQUIRE(creator.HybridType() == HybridizationType::ESemiHybrid);
        const auto &data = creator.HybridData();
        REQUIRE(data.fWrapMatId == wrapId);
        // Elasticity couples paired wraps algebraically; Darcy needs a
        // constant multiplier layer and its two signed interface materials.
        REQUIRE(data.fLagrangeData.size() == (problem == ProblemType::EDarcy ? 1 : 0));
        if (problem == ProblemType::EDarcy) {
            const auto &layer = data.fLagrangeData[0];
            REQUIRE(layer.fLagrangeMatId > wrapId);
            REQUIRE(layer.fLeftInterfaceMatId > layer.fLagrangeMatId);
            REQUIRE(layer.fRightInterfaceMatId > layer.fLeftInterfaceMatId);
            REQUIRE(layer.fLeftMultiplier == 1.);
            REQUIRE(layer.fRightMultiplier == -1.);
        }
    };
    checkMetadata(initialProblem);
    const auto otherProblem = initialProblem == ProblemType::EDarcy
        ? ProblemType::EElastic : ProblemType::EDarcy;
    creator.SetProbType(otherProblem);
    checkMetadata(otherProblem);
    creator.SetProbType(initialProblem);
    checkMetadata(initialProblem);
}

TEST_CASE("HDiv creator constructs elastic semi-hybrid interface coupling",
          "[hdiv][elasticity][semihybrid]") {
    const bool triangles = GENERATE(false, true);
    const bool hybridizeLow = GENERATE(false, true);
    const int order = GENERATE(1, 3);
    CAPTURE(triangles, hybridizeLow, order);
    auto geometry = Geometry(triangles);
    TPZHDivApproxCreator creator(geometry.get());
    Configure(creator, order, false);
    REQUIRE(creator.ShouldHybridizeLowOrderFluxes());
    creator.SetShouldHybridizeLowOrderFluxes(hybridizeLow);
    REQUIRE(creator.ShouldHybridizeLowOrderFluxes() == hybridizeLow);
    Mesh mesh(creator.CreateApproximationSpace());
    mesh->LoadReferences();

    int boundaries = 0, wraps = 0, pairs = 0;
    std::map<int64_t,std::pair<TPZAlgebraicInterface *,TPZAlgebraicInterface *>> interfaces;
    for (auto *element : mesh->ElementVec()) {
        if (!element) continue;
        if (auto *interface = dynamic_cast<TPZAlgebraicInterface *>(element)) {
            REQUIRE(interface->NConnects() == 2);
            REQUIRE(interface->Connect(0).NDof() == 3);
            REQUIRE(interface->Connect(1).NDof() == 3);
            auto &pair = interfaces[interface->ConnectIndex(1)];
            if (!pair.first) pair.first = interface;
            else {
                REQUIRE(pair.second == nullptr);
                pair.second = interface;
            }
            continue;
        }
        auto *geo = element->Reference();
        if (!geo) continue;
        if (geo->MaterialId() == -1) {
            ++boundaries;
            for (int connect = 0; connect < element->NConnects(); ++connect)
                REQUIRE_FALSE(element->Connect(connect).HasDependency());
        }
        if (geo->MaterialId() != creator.HybridData().fWrapMatId) continue;
        ++wraps;
        REQUIRE(element->NConnects() == 1);
        const auto components = FluxComponents(*element);
        TPZGeoElSide side(geo);
        const auto pairedSide = side.Neighbour().HasNeighbour(creator.HybridData().fWrapMatId);
        REQUIRE(pairedSide);
        REQUIRE(pairedSide != side);
        if (geo->Index() > pairedSide.Element()->Index()) continue;
        ++pairs;
        const auto pairedComponents = FluxComponents(*pairedSide.Element()->Reference());
        REQUIRE(components.second == pairedComponents.second);
        REQUIRE((components.first != pairedComponents.first) == hybridizeLow);
    }
    REQUIRE(boundaries == 6);
    REQUIRE(pairs == (triangles ? 3 : 1));
    REQUIRE(wraps == 2*pairs);
    REQUIRE(interfaces.size() == (hybridizeLow ? pairs : 0));
    for (const auto &entry : interfaces) {
        const auto &pair = entry.second;
        REQUIRE(pair.second != nullptr);
        REQUIRE(pair.first->ConnectIndex(0) != pair.second->ConnectIndex(0));
        REQUIRE(pair.first->Multiplier()*pair.second->Multiplier() == -1.);
    }
}

TEST_CASE("HDiv creator solves affine semi-hybrid elasticity with either low-order policy",
          "[hdiv][elasticity][semihybrid]") {
    const bool triangles = GENERATE(false, true);
    const bool hybridizeLow = GENERATE(false, true);
    const bool condensed = GENERATE(false, true);
    CAPTURE(triangles, hybridizeLow, condensed);
    auto geometry = Geometry(triangles);
    TPZHDivApproxCreator creator(geometry.get());
    Configure(creator, 1, condensed);
    creator.SetShouldHybridizeLowOrderFluxes(hybridizeLow);
    Mesh mesh(creator.CreateApproximationSpace());
    TPZLinearAnalysis analysis(mesh.get(), RenumType::ENone);
    TPZFStructMatrix<STATE> structure(mesh.get());
    analysis.SetStructuralMatrix(structure);
    TPZStepSolver<STATE> solver;
    solver.SetDirect(ELU);
    analysis.SetSolver(solver);
    analysis.Run();
    REQUIRE(std::isfinite(Norm(mesh->Solution())));

    int volumes = 0;
    for (auto *outer : mesh->ElementVec()) {
        if (!outer) continue;
        TPZStack<TPZCompEl *> elements;
        outer->GetCompElList(elements);
        for (auto *element : elements) {
            auto *geo = element->Reference();
            if (!geo || geo->Dimension() != 2 || geo->MaterialId() != 1) continue;
            ++volumes;
            TPZManVector<REAL,3> qsi(2,0.), x(3,0.);
            geo->CenterPoint(geo->NSides()-1, qsi);
            geo->X(qsi, x);
            for (const auto *name : {"displacement", "sig_x", "sig_y", "tau_xy"}) {
                const int variable = element->Material()->VariableIndex(name);
                TPZManVector<STATE,3> value(element->Material()->NSolutionVariables(variable),0.);
                element->Solution(qsi, variable, value);
                const bool displacement = std::string(name) == "displacement";
                const int components = displacement ? 2 : 1;
                REQUIRE(value.size() >= components);
                for (int component = 0; component < components; ++component)
                    REQUIRE(std::abs(value[component] - (displacement ? x[0]+x[1] : 1.)) < 1.e-7);
            }
        }
    }
    REQUIRE(volumes == (triangles ? 4 : 2));
}
