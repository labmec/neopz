/** @file
 * @brief Optional Boost Graph Library ordering implementations.
 */
#include "TPZRenumbering.h"

#include <stdexcept>

#ifdef USING_BOOST
#include <boost/graph/adjacency_list.hpp>
#include <boost/graph/compressed_sparse_row_graph.hpp>
#include <boost/graph/connected_components.hpp>
#include <boost/graph/cuthill_mckee_ordering.hpp>
#include <boost/graph/sloan_ordering.hpp>
#include <vector>

namespace {
using BoostGraph = boost::adjacency_list<
    boost::setS, boost::vecS, boost::undirectedS,
    boost::property<boost::vertex_color_t, boost::default_color_type,
    boost::property<boost::vertex_degree_t, int64_t,
    boost::property<boost::vertex_priority_t, double>>>>;
using Vertex = boost::graph_traits<BoostGraph>::vertex_descriptor;

void CompressedOrdering(const TPZVec<int64_t>& nodegraph,
                        const TPZVec<int64_t>& nodegraphindex,
                        TPZVec<int64_t>& order)
{
    using CompressedGraph = boost::compressed_sparse_row_graph<boost::directedS>;
    const int64_t nnodes = nodegraphindex.size() - 1;
    std::vector<std::pair<std::size_t, std::size_t>> edges;
    for (int64_t node = 0; node < nnodes; ++node) {
        for (int64_t i = nodegraphindex[node]; i < nodegraphindex[node + 1]; ++i) {
            edges.emplace_back(node, nodegraph[i]);
            edges.emplace_back(nodegraph[i], node);
        }
    }
    CompressedGraph graph(boost::edges_are_unsorted_multi_pass,
                          edges.begin(), edges.end(), nnodes);
    std::vector<std::size_t> result(nnodes);
    const auto end = boost::cuthill_mckee_ordering(graph, result.begin());
    if (end != result.end()) {
        throw std::runtime_error("Boost compressed ordering omitted graph vertices");
    }
    order.Resize(nnodes);
    for (int64_t next = 0; next < nnodes; ++next) order[next] = result[next];
}
}
#endif

void TPZRenumbering::ResequenceBoost(const TPZVec<int64_t>& nodegraph,
                                    const TPZVec<int64_t>& nodegraphindex,
                                    RenumType type,
                                    TPZVec<int64_t>& order)
{
#ifdef USING_BOOST
    const int64_t nnodes = nodegraphindex.size() - 1;
    order.Resize(nnodes);
    if (nnodes == 0) return;
    if (type == RenumType::EBoostCuthillMcKeeCompressed) {
        CompressedOrdering(nodegraph, nodegraphindex, order);
        return;
    }
    BoostGraph graph(nnodes);
    for (int64_t node = 0; node < nnodes; ++node) {
        for (int64_t i = nodegraphindex[node]; i < nodegraphindex[node + 1]; ++i) {
            if (node < nodegraph[i]) boost::add_edge(node, nodegraph[i], graph);
        }
    }

    // Explicit-root CM and Sloan visit one component. Build local graphs so all
    // modes include disconnected components and isolated nodes exactly once.
    std::vector<int64_t> component(nnodes);
    const int64_t ncomponents = boost::connected_components(graph, component.data());
    std::vector<std::vector<int64_t>> members(ncomponents);
    for (int64_t node = 0; node < nnodes; ++node) {
        members[component[node]].push_back(node);
    }
    std::vector<int64_t> localindex(nnodes);
    int64_t next = 0;
    for (const auto& nodes : members) {
        BoostGraph local(nodes.size());
        for (std::size_t i = 0; i < nodes.size(); ++i) localindex[nodes[i]] = i;
        for (const int64_t node : nodes) {
            for (int64_t i = nodegraphindex[node]; i < nodegraphindex[node + 1]; ++i) {
                const int64_t adjacent = nodegraph[i];
                if (node < adjacent) {
                    boost::add_edge(localindex[node], localindex[adjacent], local);
                }
            }
        }
        auto degree = boost::get(boost::vertex_degree, local);
        auto color = boost::get(boost::vertex_color, local);
        for (std::size_t node = 0; node < nodes.size(); ++node) {
            boost::put(degree, node, boost::degree(node, local));
        }
        std::vector<Vertex> result(nodes.size());
        auto end = result.begin();
        switch (type) {
            case RenumType::EBoostCuthillMcKee:
                end = boost::cuthill_mckee_ordering(
                    local, boost::vertex(0, local), result.begin(), color, degree);
                break;
            case RenumType::EBoostCuthillMcKeeExpensive:
                end = boost::cuthill_mckee_ordering(
                    local, result.begin(), color, degree);
                break;
            case RenumType::EBoostSloan: {
                const Vertex start = boost::vertex(0, local);
                int eccentricity = 0;
                const Vertex finish = boost::pseudo_peripheral_pair(
                    local, start, eccentricity, color, degree);
                end = boost::sloan_ordering(
                    local, start, finish, result.begin(), color, degree,
                    boost::get(boost::vertex_priority, local));
                break;
            }
            default:
                throw std::invalid_argument("Invalid Boost renumbering scheme");
        }
        if (end != result.end()) {
            throw std::runtime_error("Boost ordering omitted graph vertices");
        }
        for (const Vertex node : result) order[next++] = nodes[node];
    }
#else
    throw std::runtime_error("Boost renumbering requires USING_BOOST=ON");
#endif
}
