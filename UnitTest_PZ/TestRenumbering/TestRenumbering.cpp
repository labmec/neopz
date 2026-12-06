#include "TPZRenumbering.h"
#include "TPZGeoMeshTools.h"
#include "MMeshType.h"
#include "Poisson/TPZMatPoisson.h"
#include "pzcmesh.h"
#include "pzgmesh.h"
#include "pzstack.h"
#include <catch2/catch_test_macros.hpp>
#include <algorithm>
#include <stdexcept>
#include <type_traits>
#include <vector>

static_assert(std::is_final<TPZRenumbering>::value,
              "Renumbering has one concrete API and no derived algorithms");
static_assert(!std::is_default_constructible<TPZRenumbering>::value,
              "The stateless API cannot retain mesh or graph data");

namespace {

std::vector<RenumType> Schemes()
{
    std::vector<RenumType> schemes{
        RenumType::ENone, RenumType::EDefault, RenumType::ESloan,
        RenumType::ECutHillMcKee, RenumType::ECutHillMcKeeFast,
        RenumType::EMetis, RenumType::ELegacySloan};
#if defined(USING_BOOST) || defined(PZ_USING_BOOST)
    schemes.insert(schemes.end(), {
        RenumType::EBoostCuthillMcKee, RenumType::EBoostCuthillMcKeeExpensive,
        RenumType::EBoostSloan, RenumType::EBoostCuthillMcKeeCompressed});
#endif
    return schemes;
}

void CheckPermutation(int64_t nnodes, const TPZVec<int64_t> &perm,
                      const TPZVec<int64_t> &iperm)
{
    REQUIRE(perm.size() == nnodes);
    REQUIRE(iperm.size() == nnodes);
    std::vector<bool> seen(nnodes, false);
    for (int64_t old = 0; old < nnodes; ++old) {
        REQUIRE(perm[old] >= 0);
        REQUIRE(perm[old] < nnodes);
        CHECK_FALSE(seen[perm[old]]);
        seen[perm[old]] = true;
        CHECK(iperm[perm[old]] == old);
    }
}

TPZAutoPointer<TPZCompMesh> CreateMesh()
{
    const TPZManVector<REAL, 3> min{0., 0., 0.}, max{1., 1., 0.};
    const TPZManVector<int, 2> divisions{3, 2};
    const TPZManVector<int, 1> materials{1};
    TPZAutoPointer<TPZGeoMesh> geometry = TPZGeoMeshTools::CreateGeoMeshOnGrid(
        2, min, max, materials, divisions, MMeshType::EQuadrilateral, false);
    TPZAutoPointer<TPZCompMesh> mesh = new TPZCompMesh(geometry);
    mesh->SetDimModel(2);
    mesh->SetDefaultOrder(3);
    mesh->SetAllCreateFunctionsContinuous();
    mesh->InsertMaterialObject(new TPZMatPoisson<STATE>(1, 2));
    mesh->AutoBuild();
    return mesh;
}

STATE ConnectValue(int64_t connect, int64_t dof, int column)
{
    return static_cast<STATE>(10000 * (connect + 1) + 10 * dof + column);
}

} // namespace

TEST_CASE("Renumbering returns bijections for every supported scheme", "[renumbering]")
{
    struct Graph {
        int64_t nodes;
        TPZVec<int64_t> elements;
        TPZVec<int64_t> offsets;
    };
    const std::vector<Graph> graphs{
        {0, {}, {0}},
        {1, {}, {0}},
        {7, {}, {0}},
        {7, {0, 4, 4, 2, 2, 6, 6, 1, 1, 5, 5, 3}, {0, 2, 4, 6, 8, 10, 12}},
        {8, {0, 2, 2, 1, 4, 5, 5, 6}, {0, 2, 4, 6, 8}}};
    for (const auto scheme : Schemes()) {
        for (const auto &graph : graphs) {
            CAPTURE(static_cast<int>(scheme), graph.nodes, graph.elements);
            TPZVec<int64_t> perm, iperm;
            TPZRenumbering::Resequence(graph.nodes, graph.elements, graph.offsets,
                                      perm, iperm, scheme);
            CheckPermutation(graph.nodes, perm, iperm);
            if (scheme == RenumType::ENone) {
                for (int64_t node = 0; node < graph.nodes; ++node) {
                    CHECK(perm[node] == node);
                    CHECK(iperm[node] == node);
                }
            }
        }
    }
}

TEST_CASE("Native Cuthill McKee reduces a scrambled path and reverses its order",
          "[renumbering]")
{
    const TPZVec<int64_t> elements{0, 4, 4, 2, 2, 6, 6, 1, 1, 5, 5, 3};
    const TPZVec<int64_t> offsets{0, 2, 4, 6, 8, 10, 12};
    TPZVec<int64_t> forward, forwardInverse, reverse, reverseInverse;
    TPZRenumbering::Resequence(7, elements, offsets, forward, forwardInverse,
                              RenumType::ECutHillMcKeeFast);
    TPZRenumbering::Resequence(7, elements, offsets, reverse, reverseInverse,
                              RenumType::ECutHillMcKee);
    for (int64_t node = 0; node < 7; ++node) {
        CHECK(reverseInverse[node] == forwardInverse[6 - node]);
        CHECK(reverse[node] == 6 - forward[node]);
    }
    for (int64_t edge = 0; edge < 6; ++edge) {
        const auto left = forward[elements[2 * edge]];
        const auto right = forward[elements[2 * edge + 1]];
        CHECK((left == right + 1 || right == left + 1));
    }
}

TEST_CASE("Graph conversion removes repeated adjacency and retains isolated nodes",
          "[renumbering]")
{
    const TPZVec<int64_t> elements{0, 0, 2, 2, 2, 1};
    const TPZVec<int64_t> offsets{0, 4, 6};
    TPZManVector<int64_t> adjacency, index;
    TPZRenumbering::ConvertGraph(4, elements, offsets, adjacency, index);
    const TPZVec<int64_t> expectedAdjacency{2, 2, 0, 1};
    const TPZVec<int64_t> expectedIndex{0, 1, 2, 4, 4};
    REQUIRE(adjacency.size() == expectedAdjacency.size());
    REQUIRE(index.size() == expectedIndex.size());
    for (int64_t i = 0; i < adjacency.size(); ++i) CHECK(adjacency[i] == expectedAdjacency[i]);
    for (int64_t i = 0; i < index.size(); ++i) CHECK(index[i] == expectedIndex[i]);
}

TEST_CASE("Renumbering rejects invalid graph inputs and scheme values", "[renumbering]")
{
    TPZVec<int64_t> perm, iperm;
    const auto invalid = [&perm, &iperm](int64_t nodes, const TPZVec<int64_t> &graph,
                                       const TPZVec<int64_t> &index) {
        REQUIRE_THROWS_AS(TPZRenumbering::Resequence(nodes, graph, index, perm, iperm),
                          std::invalid_argument);
    };
    invalid(-1, {}, {0});
    invalid(2, {}, {});
    invalid(2, {0}, {1, 1});
    invalid(2, {0, 1}, {0, 2, 1});
    invalid(2, {0, 1}, {0, 1});
    invalid(2, {-1}, {0, 1});
    invalid(2, {2}, {0, 1});
    REQUIRE_THROWS_AS(TPZRenumbering::EffectiveScheme(static_cast<RenumType>(-1)),
                      std::invalid_argument);
#if !defined(USING_BOOST) && !defined(PZ_USING_BOOST)
    REQUIRE_THROWS(TPZRenumbering::EffectiveScheme(RenumType::EBoostSloan));
#endif
}

TEST_CASE("Default renumbering resolves to an available backend", "[renumbering]")
{
#ifdef PZ_USING_METIS
    CHECK(TPZRenumbering::EffectiveScheme(RenumType::EDefault) == RenumType::EMetis);
    CHECK(TPZRenumbering::EffectiveScheme(RenumType::EMetis) == RenumType::EMetis);
#else
    CHECK(TPZRenumbering::EffectiveScheme(RenumType::EDefault) == RenumType::ESloan);
    CHECK(TPZRenumbering::EffectiveScheme(RenumType::EMetis) == RenumType::ESloan);
#endif
}

TEST_CASE("Applying renumbering preserves connect blocks and all solution columns",
          "[renumbering][mesh]")
{
    for (const auto scheme : Schemes()) {
        CAPTURE(static_cast<int>(scheme));
        auto mesh = CreateMesh();
        const auto nconnects = mesh->NConnects();
        const auto rows = mesh->Block().Dim();
        REQUIRE(nconnects > 0);
        mesh->Solution().Redim(rows, 2);
        TPZFMatrix<STATE> &solution = mesh->Solution();
        std::vector<int64_t> originalSequence(nconnects), blockSize(nconnects);
        for (int64_t connect = 0; connect < nconnects; ++connect) {
            const auto sequence = mesh->ConnectVec()[connect].SequenceNumber();
            REQUIRE(sequence >= 0);
            originalSequence[connect] = sequence;
            blockSize[connect] = mesh->Block().Size(sequence);
            const auto position = mesh->Block().Position(sequence);
            for (int64_t dof = 0; dof < blockSize[connect]; ++dof) {
                for (int column = 0; column < 2; ++column) {
                    solution(position + dof, column) = ConnectValue(connect, dof, column);
                }
            }
        }
        TPZStack<int64_t> graph, offsets;
        mesh->ComputeElGraph(graph, offsets);
        TPZVec<int64_t> expected, inverse;
        TPZRenumbering::Resequence(mesh->NIndependentConnects(), graph, offsets,
                                  expected, inverse, scheme);
        TPZRenumbering::Apply(*mesh.operator->(), scheme);
        REQUIRE(mesh->NConnects() == nconnects);
        REQUIRE(mesh->Solution().Rows() == rows);
        REQUIRE(mesh->Solution().Cols() == 2);
        for (int64_t connect = 0; connect < nconnects; ++connect) {
            const auto sequence = mesh->ConnectVec()[connect].SequenceNumber();
            CHECK(sequence == expected[originalSequence[connect]]);
            REQUIRE(mesh->Block().Size(sequence) == blockSize[connect]);
            const auto position = mesh->Block().Position(sequence);
            for (int64_t dof = 0; dof < blockSize[connect]; ++dof) {
                for (int column = 0; column < 2; ++column) {
                    CHECK(solution(position + dof, column) == ConnectValue(connect, dof, column));
                }
            }
        }
    }
}
