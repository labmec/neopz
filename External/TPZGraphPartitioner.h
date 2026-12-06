/** @file
 * @brief Stateless METIS partitioning of an element graph.
 */
#ifndef TPZGRAPHPARTITIONER_H
#define TPZGRAPHPARTITIONER_H

#include "pzvec.h"

/** @brief Partition elements that share nodes into subdomains. */
class TPZGraphPartitioner final {
public:
    TPZGraphPartitioner() = delete;

    /** @brief Store one subdomain index per element in domains.
     * The element graph uses zero-based CSR indexing. nodeweights contains
     * optional equation counts used when forming the element adjacency graph.
     * Partitioning requires a build configured with USING_METIS.
     */
    static void Partition(int nparts, int64_t nnodes,
                          const TPZVec<int64_t>& elgraph,
                          const TPZVec<int64_t>& index,
                          TPZVec<int>& domains,
                          const TPZVec<int>& nodeweights = {});
};

#endif
