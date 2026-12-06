#ifndef TPZRENUMBERINGGRAPHINTERNAL_H
#define TPZRENUMBERINGGRAPHINTERNAL_H

#include "pzvec.h"
#include <algorithm>
#include <cstdint>
#include <limits>
#include <map>
#include <utility>
#include <vector>

// Shared implementation details for the native ordering algorithms.
namespace pzrenumbering {

struct GraphView {
    const TPZVec<int64_t> &fAdjacency;
    const TPZVec<int64_t> &fIndex;

    int64_t NNodes() const { return fIndex.size() - 1; }
    int64_t Degree(int64_t node) const { return fIndex[node + 1] - fIndex[node]; }

    int64_t SmallestDegree(const std::vector<bool> &excluded) const
    {
        int64_t result = -1;
        int64_t degree = std::numeric_limits<int64_t>::max();
        for (int64_t node = 0; node < NNodes(); ++node) {
            if (!excluded[node] && Degree(node) < degree) {
                result = node;
                degree = Degree(node);
            }
        }
        return result;
    }

    // Preserve the traversal order of the original rooted level structure.
    std::vector<std::vector<int64_t>> Levels(int64_t root) const
    {
        std::vector<std::vector<int64_t>> levels;
        if (root < 0) return levels;
        std::vector<bool> visited(NNodes(), false);
        visited[root] = true;
        std::vector<int64_t> current{root};
        while (!current.empty()) {
            levels.push_back(std::move(current));
            current.clear();
            for (const auto node : levels.back()) {
                for (auto i = fIndex[node]; i < fIndex[node + 1]; ++i) {
                    const auto adjacent = fAdjacency[i];
                    if (!visited[adjacent]) {
                        visited[adjacent] = true;
                        current.push_back(adjacent);
                    }
                }
            }
        }
        return levels;
    }

    void PseudoPeripheralNodes(const std::vector<bool> &excluded,
                               int64_t &start, int64_t &end) const
    {
        start = SmallestDegree(excluded);
        end = start;
        if (start < 0) return;
        auto levels = Levels(start);
        for (int count = 0; count < 10; ++count) {
            const auto previousStart = start;
            const auto previousEnd = end;
            auto last = levels.back();
            std::stable_sort(last.begin(), last.end(), [this](int64_t a, int64_t b) {
                return Degree(a) < Degree(b);
            });

            // Sloan's candidate reduction keeps the last node of each degree.
            const auto maximumCandidates = (last.size() + 2) / 2;
            std::map<int64_t, int64_t> candidates;
            for (const auto node : last) candidates[Degree(node)] = node;
            int64_t width = std::numeric_limits<int64_t>::max();
            const auto height = levels.size();
            std::size_t candidateIndex = 0;
            for (const auto &candidate : candidates) {
                if (candidateIndex++ == maximumCandidates) break;
                auto candidateLevels = Levels(candidate.second);
                int64_t candidateWidth = 0;
                for (const auto &level : candidateLevels) {
                    candidateWidth = std::max(candidateWidth,
                                              static_cast<int64_t>(level.size()));
                }
                if (candidateLevels.size() > height && candidateWidth < width) {
                    start = candidate.second;
                    levels = std::move(candidateLevels);
                    break;
                }
                if (candidateWidth < width) {
                    end = candidate.second;
                    width = candidateWidth;
                }
            }
            if (start == previousStart && end == previousEnd) break;
        }
    }
};

} // namespace pzrenumbering

#endif
