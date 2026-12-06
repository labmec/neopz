#include "TPZRenumbering.h"
#include "TPZRenumberingGraphInternal.h"
#include <algorithm>
#include <queue>
#include <vector>

void TPZRenumbering::ResequenceCuthillMcKee(
    const TPZVec<int64_t> &nodegraph,
    const TPZVec<int64_t> &nodegraphindex,
    bool reverse,
    TPZVec<int64_t> &order)
{
    const pzrenumbering::GraphView graph{nodegraph, nodegraphindex};
    const auto nnodes = graph.NNodes();
    order.Resize(nnodes);
    std::vector<bool> explored(nnodes, false);
    std::queue<int64_t> queue;
    std::vector<int64_t> adjacent;
    int64_t numbered = 0;
    bool firstComponent = true;
    while (numbered < nnodes) {
        int64_t root = -1;
        if (firstComponent) {
            int64_t end = -1;
            graph.PseudoPeripheralNodes(explored, root, end);
            firstComponent = false;
        } else {
            root = graph.SmallestDegree(explored);
        }
        explored[root] = true;
        queue.push(root);
        while (!queue.empty()) {
            const auto node = queue.front();
            queue.pop();
            order[numbered++] = node;
            adjacent.clear();
            for (auto i = nodegraphindex[node]; i < nodegraphindex[node + 1]; ++i) {
                const auto neighbor = nodegraph[i];
                if (!explored[neighbor]) adjacent.push_back(neighbor);
            }
            std::stable_sort(adjacent.begin(), adjacent.end(),
                             [&graph](int64_t a, int64_t b) {
                                 return graph.Degree(a) < graph.Degree(b);
                             });
            for (const auto neighbor : adjacent) {
                if (!explored[neighbor]) {
                    explored[neighbor] = true;
                    queue.push(neighbor);
                }
            }
        }
    }
    if (reverse && nnodes > 1) std::reverse(order.begin(), order.end());
}
