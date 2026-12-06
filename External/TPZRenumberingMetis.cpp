/** @file
 * @brief METIS ordering and element partitioning adapters.
 */
#include "TPZRenumbering.h"
#include "TPZGraphPartitioner.h"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>

#ifdef PZ_USING_METIS
extern "C" {
#include "metis.h"
}

namespace {
idx_t MetisIndex(int64_t value)
{
    if (value < 0 || value > std::numeric_limits<idx_t>::max()) {
        throw std::overflow_error("Graph index exceeds the METIS integer range");
    }
    return static_cast<idx_t>(value);
}

void MetisGraph(const TPZVec<int64_t>& graph,
                const TPZVec<int64_t>& index,
                TPZVec<idx_t>& adjacency,
                TPZVec<idx_t>& offsets)
{
    const int64_t nentries = index[index.size() - 1];
    MetisIndex(nentries);
    // Keep a valid pointer even when all vertices are isolated.
    adjacency.Resize(std::max<int64_t>(nentries, 1), 0);
    for (int64_t i = 0; i < nentries; ++i) {
        adjacency[i] = MetisIndex(graph[i]);
    }
    offsets.Resize(index.size());
    for (int64_t i = 0; i < index.size(); ++i) {
        offsets[i] = MetisIndex(index[i]);
    }
}

void CheckMetis(int status, const char* operation)
{
    if (status != METIS_OK) {
        throw std::runtime_error(std::string(operation) +
                                 " failed with METIS status " +
                                 std::to_string(status));
    }
}
}
#endif

void TPZRenumbering::ResequenceMetis(const TPZVec<int64_t>& nodegraph,
                                    const TPZVec<int64_t>& nodegraphindex,
                                    TPZVec<int64_t>& order)
{
#ifdef PZ_USING_METIS
    idx_t nnodes = MetisIndex(nodegraphindex.size() - 1);
    order.Resize(nnodes);
    if (nnodes == 0) return;

    TPZVec<idx_t> adjacency, offsets;
    MetisGraph(nodegraph, nodegraphindex, adjacency, offsets);
    TPZVec<idx_t> options(METIS_NOPTIONS);
    CheckMetis(METIS_SetDefaultOptions(&options[0]), "METIS_SetDefaultOptions");
    options[METIS_OPTION_NUMBERING] = 0;
    TPZVec<idx_t> permutation(nnodes), inverse(nnodes);
    CheckMetis(METIS_NodeND(&nnodes, &offsets[0], &adjacency[0], nullptr,
                           &options[0], &permutation[0], &inverse[0]),
               "METIS_NodeND");
    // METIS perm[new] = old is exactly the internal ordering contract.
    for (idx_t next = 0; next < nnodes; ++next) {
        order[next] = permutation[next];
    }
#else
    throw std::runtime_error("METIS renumbering requires USING_METIS=ON");
#endif
}

void TPZGraphPartitioner::Partition(int nparts, int64_t nnodes,
                                   const TPZVec<int64_t>& elgraph,
                                   const TPZVec<int64_t>& index,
                                   TPZVec<int>& domains,
                                   const TPZVec<int>& nodeweights)
{
    if (nparts < 1) {
        throw std::invalid_argument("The number of graph partitions must be positive");
    }
    TPZVec<int64_t> adjacency, offsets;
    TPZVec<int> weights;
    TPZRenumbering::ConvertToElementoToElementGraph(
        nnodes, elgraph, index, adjacency, weights, offsets, nodeweights);
    const int64_t nelements = offsets.size() - 1;
    domains.Resize(nelements, 0);
    domains.Fill(0);
    if (nelements == 0 || nparts == 1) return;
    if (nparts > nelements) {
        throw std::invalid_argument("The number of partitions exceeds the element count");
    }
#ifdef PZ_USING_METIS
    idx_t nvertices = MetisIndex(nelements);
    idx_t parts = MetisIndex(nparts);
    TPZVec<idx_t> metisadjacency, metisoffsets;
    MetisGraph(adjacency, offsets, metisadjacency, metisoffsets);
    TPZVec<idx_t> options(METIS_NOPTIONS);
    CheckMetis(METIS_SetDefaultOptions(&options[0]), "METIS_SetDefaultOptions");
    options[METIS_OPTION_NUMBERING] = 0;
    idx_t constraints = 1;
    idx_t cut = 0;
    TPZVec<idx_t> result(nvertices, 0);
    // Preserve the existing unweighted partitioning policy.
    CheckMetis(METIS_PartGraphRecursive(
                   &nvertices, &constraints, &metisoffsets[0], &metisadjacency[0],
                   nullptr, nullptr, nullptr, &parts, nullptr, nullptr,
                   &options[0], &cut, &result[0]),
               "METIS_PartGraphRecursive");
    for (idx_t vertex = 0; vertex < nvertices; ++vertex) {
        domains[vertex] = static_cast<int>(result[vertex]);
    }
#else
    throw std::runtime_error("Graph partitioning requires USING_METIS=ON");
#endif
}
