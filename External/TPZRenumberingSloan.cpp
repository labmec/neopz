#include "TPZRenumbering.h"
#include "TPZRenumberingGraphInternal.h"
#include <cstdint>
#include <vector>

void TPZRenumbering::ResequenceSloan(
    const TPZVec<int64_t> &nodegraph,
    const TPZVec<int64_t> &nodegraphindex,
    TPZVec<int64_t> &order)
{
    const pzrenumbering::GraphView graph{nodegraph, nodegraphindex};
    const auto nnodes = graph.NNodes();
    order.Resize(nnodes);
    enum NodeStatus { EInactive, EPreActive, EActive, EPostActive };
    constexpr int64_t distanceWeight = 1;
    constexpr int64_t degreeWeight = 2;
    std::vector<NodeStatus> status(nnodes, EInactive);
    std::vector<int64_t> priority(nnodes, 0);
    std::vector<bool> numbered(nnodes, false);
    std::vector<bool> enqueued(nnodes, false);
    std::vector<int64_t> queue;
    queue.reserve(nnodes);
    const auto enqueue = [&queue, &enqueued](int64_t node) {
        if (enqueued[node]) return false;
        enqueued[node] = true;
        queue.push_back(node);
        return true;
    };

    int64_t next = 0;
    while (next < nnodes) {
        int64_t start = -1, end = -1;
        graph.PseudoPeripheralNodes(numbered, start, end);
        const auto levels = graph.Levels(end);
        for (std::size_t distance = 0; distance < levels.size(); ++distance) {
            for (const auto node : levels[distance]) {
                priority[node] = distanceWeight * static_cast<int64_t>(distance)
                               - degreeWeight * (graph.Degree(node) + 1);
            }
        }
        status[start] = EPreActive;
        enqueue(start);
        while (!queue.empty()) {
            // The original list resolves equal priorities by current list order.
            std::size_t highest = 0;
            for (std::size_t i = 1; i < queue.size(); ++i) {
                if (priority[queue[i]] > priority[queue[highest]]) highest = i;
            }
            const auto node = queue[highest];
            queue[highest] = queue.back();
            queue.pop_back();
            if (status[node] == EPreActive) {
                for (auto i = nodegraphindex[node]; i < nodegraphindex[node + 1]; ++i) {
                    const auto adjacent = nodegraph[i];
                    priority[adjacent] += degreeWeight;
                    if (enqueue(adjacent) && status[adjacent] == EInactive) {
                        status[adjacent] = EPreActive;
                    }
                }
            }
            order[next++] = node;
            status[node] = EPostActive;
            numbered[node] = true;
            for (auto i = nodegraphindex[node]; i < nodegraphindex[node + 1]; ++i) {
                const auto adjacent = nodegraph[i];
                if (status[adjacent] != EPreActive) continue;
                status[adjacent] = EActive;
                priority[adjacent] += degreeWeight;
                for (auto j = nodegraphindex[adjacent];
                     j < nodegraphindex[adjacent + 1]; ++j) {
                    const auto neighbor = nodegraph[j];
                    if (status[neighbor] != EPostActive) priority[neighbor] += degreeWeight;
                    if (enqueue(neighbor) && status[neighbor] == EInactive) {
                        status[neighbor] = EPreActive;
                    }
                }
            }
        }
    }
}
