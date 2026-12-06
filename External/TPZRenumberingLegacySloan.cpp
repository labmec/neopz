/** @file
 * @brief Adapter to the bundled one-based Sloan routines.
 */
#include "TPZRenumbering.h"
#include "sloan.h"

#include <algorithm>
#include <limits>
#include <mutex>
#include <stdexcept>

void TPZRenumbering::ResequenceLegacySloan(
    int64_t nnodes, const TPZVec<int64_t>& elgraph,
    const TPZVec<int64_t>& index, TPZVec<int64_t>& order)
{
    order.Resize(nnodes);
    if (nnodes == 0) return;
    int64_t nelements = index.size() - 1;
    int64_t incidences = elgraph.size();
    int64_t capacity = 0;
    const auto maxindex = std::numeric_limits<int64_t>::max();
    for (int64_t el = 0; el < nelements; ++el) {
        const int64_t count = index[el + 1] - index[el];
        if (count > 1) {
            if (count > (maxindex - capacity) / (count - 1)) {
                throw std::overflow_error("Legacy Sloan adjacency is too large");
            }
            capacity += count * (count - 1);
        }
    }
    if (capacity == maxindex || nnodes > (maxindex - 2) / 3) {
        throw std::overflow_error("Legacy Sloan workspace is too large");
    }
    // Leading storage makes the translated routines' one-based adjustments valid.
    TPZVec<int64_t> elements(std::max<int64_t>(elgraph.size(), 1) + 1, 0);
    TPZVec<int64_t> elementindex(index.size() + 1, 0);
    for (int64_t i = 0; i < elgraph.size(); ++i) elements[i + 1] = elgraph[i] + 1;
    for (int64_t i = 0; i < index.size(); ++i) elementindex[i + 1] = index[i] + 1;
    TPZVec<int64_t> adjacency(std::max<int64_t>(capacity, 1) + 1, 0);
    TPZVec<int64_t> offsets(nnodes + 2, 0);
    TPZVec<int64_t> numbers(nnodes + 1, 0);
    TPZVec<int64_t> workspace(3 * nnodes + 2, 0);
    int status = 0;
    int64_t oldprofile = 0, newprofile = 0;

    // label_ and its helpers contain static local workspace.
    static std::mutex sloanmutex;
    {
        std::lock_guard<std::mutex> lock(sloanmutex);
        gegra_(&nnodes, &nelements, &incidences, &elements[1], &elementindex[1],
               &capacity, &adjacency[1], &offsets[1], &status);
        if (status != 0) {
            throw std::runtime_error("Legacy Sloan could not construct the node graph");
        }
        int64_t nedges = offsets[nnodes + 1] - 1;
        label_(&nnodes, &nedges, &adjacency[1], &offsets[1], &numbers[1],
               &workspace[1], &oldprofile, &newprofile);
    }
    TPZVec<int> seen(nnodes, 0);
    for (int64_t old = 0; old < nnodes; ++old) {
        const int64_t next = numbers[old + 1] - 1;
        if (next < 0 || next >= nnodes || seen[next]) {
            throw std::runtime_error("Legacy Sloan returned an invalid ordering");
        }
        seen[next] = 1;
        order[next] = old;
    }
}
