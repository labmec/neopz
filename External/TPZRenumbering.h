/** @file
 * @brief Stateless mesh renumbering and graph utilities.
 */
#ifndef TPZRENUMBERING_H
#define TPZRENUMBERING_H

#include "pzvec.h"
#include "pzmanvector.h"
#include <iostream>
#include <set>
#include <string>

class TPZCompMesh;

/** @brief Renumbering schemes. The original six values retain their numbering. */
enum class RenumType {
    ENone,                    ///< Identity ordering; Apply leaves the mesh unchanged.
    EDefault,                 ///< METIS when available, otherwise native Sloan.
    ESloan,                   ///< Native Sloan ordering.
    ECutHillMcKee,            ///< Native reverse Cuthill--McKee (historical name).
    ECutHillMcKeeFast,        ///< Native forward Cuthill--McKee (historical name).
    EMetis,                   ///< METIS nested dissection; falls back to Sloan if unavailable.
    ELegacySloan,             ///< Bundled Sloan routines.
    EBoostCuthillMcKee,        ///< Boost Cuthill--McKee.
    EBoostCuthillMcKeeExpensive,///< Boost Cuthill--McKee with peripheral-root selection.
    EBoostSloan,               ///< Boost Sloan ordering.
    EBoostCuthillMcKeeCompressed///< Boost Cuthill--McKee using a compressed graph.
};

/**
 * @brief Computes and applies node sequence orderings without persistent state.
 * @ingroup util
 *
 * All graph indices are zero based. Element CSR offsets contain nel+1 entries,
 * starting at zero and ending at elgraph.size(). The explicit node count keeps
 * isolated nodes that do not occur in any element. No mesh pointer or workspace
 * is retained after an operation returns.
 */
class TPZRenumbering final {
public:
    TPZRenumbering() = delete;

    /** @brief Apply an ordering to independent connects, without saddle-point ordering. */
    static void Apply(TPZCompMesh& mesh, RenumType type = RenumType::EDefault);

    /** @brief Compute an ordering without modifying a mesh.
     * perm[old] = new and iperm[new] = old; both have nnodes entries.
     */
    static void Resequence(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                          const TPZVec<int64_t>& elgraphindex,
                          TPZVec<int64_t>& perm, TPZVec<int64_t>& iperm,
                          RenumType type = RenumType::EDefault);

    /** @brief Resolve defaults and the historical METIS fallback.
     * Throws for an invalid scheme or an explicitly requested unavailable Boost backend.
     */
    static RenumType EffectiveScheme(RenumType type);

    /** @brief Build sorted, unique node adjacency, excluding self edges. */
    static void ConvertGraph(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                             const TPZVec<int64_t>& elgraphindex,
                             TPZManVector<int64_t>& nodegraph,
                             TPZManVector<int64_t>& nodegraphindex);

    /** @brief Transpose the element-to-node incidence graph. */
    static void NodeToElGraph(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                              const TPZVec<int64_t>& elgraphindex,
                              TPZVec<int64_t>& nodetoelgraph,
                              TPZVec<int64_t>& nodetoelgraphindex);

    /** @brief Build element adjacency and weights from shared nodes.
     * Without nodeweights the edge weights are zero, as in the previous API.
     */
    static void ConvertToElementoToElementGraph(
        int64_t nnodes, const TPZVec<int64_t>& elgraph,
        const TPZVec<int64_t>& elgraphindex, TPZVec<int64_t>& eltoelgraph,
        TPZVec<int>& eltoelweight, TPZVec<int64_t>& eltoelgraphindex,
        const TPZVec<int>& nodeweights = {});

    static int64_t ColorNodes(TPZVec<int64_t>& nodegraph,
                              TPZVec<int64_t>& nodegraphindex,
                              TPZVec<int>& family, TPZVec<int>& colors);

    /** @brief Color elements so elements sharing a connect have different colors. */
    static int64_t ColorElements(const TPZCompMesh* cmesh,
                                 const TPZVec<int64_t>& elementIndices,
                                 TPZVec<int64_t>& elementColors);

    static void Print(const TPZVec<int64_t>& graph,
                      const TPZVec<int64_t>& graphindex,
                      const std::string name = "", std::ostream& out = std::cout);

    static void PlotElementGroups(const std::string& filename, TPZCompMesh* cmesh);

    static void CornerEqs(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                          const TPZVec<int64_t>& elgraphindex,
                          unsigned int mincorners, int64_t nelconsider,
                          const std::set<int>& eligible, std::set<int>& cornernodes);

private:
    static void ResequenceSloan(const TPZVec<int64_t>& nodegraph,
                               const TPZVec<int64_t>& nodegraphindex,
                               TPZVec<int64_t>& order);
    static void ResequenceCuthillMcKee(const TPZVec<int64_t>& nodegraph,
                                     const TPZVec<int64_t>& nodegraphindex,
                                     bool reverse, TPZVec<int64_t>& order);
    static void ResequenceMetis(const TPZVec<int64_t>& nodegraph,
                               const TPZVec<int64_t>& nodegraphindex,
                               TPZVec<int64_t>& order);
    static void ResequenceLegacySloan(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                                     const TPZVec<int64_t>& elgraphindex,
                                     TPZVec<int64_t>& order);
    static void ResequenceBoost(const TPZVec<int64_t>& nodegraph,
                               const TPZVec<int64_t>& nodegraphindex,
                               RenumType type, TPZVec<int64_t>& order);
};

/** @brief Renumber a mesh according to geometric position. */
void ResequenceByGeometry(TPZCompMesh* cmesh, const TPZVec<REAL>& normal);

#endif // TPZRENUMBERING_H
