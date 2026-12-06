/**
 * @file
 * @brief Contains the implementation of the TPZRenumbering methods. 
 */

#include "TPZRenumbering.h"
#include "pzvec.h"
#include "pzerror.h"
#include "pzstack.h"
#include "pzvec_extras.h"
#include <map>
#include <set>
#include <algorithm>
#include "pzlog.h"
#include <stdexcept>
#include <vector>

#include "TPZSimpleTimer.h"
#include "pzcmesh.h"
#include "pzcompel.h"
#include "TPZThreadPool.h"
#include "TPZVTKGeoMesh.h"

#ifdef PZ_LOG
static TPZLogger logger("pz.renumbering");
#endif

using namespace std;

namespace {
void ValidateElementGraph(int64_t nnodes, const TPZVec<int64_t>& graph,
                          const TPZVec<int64_t>& index)
{
    if (nnodes < 0 || index.size() == 0 || index[0] != 0) {
        throw std::invalid_argument("TPZRenumbering: invalid node count or CSR offsets");
    }
    for (int64_t i = 1; i < index.size(); ++i) {
        if (index[i] < index[i - 1] || index[i] > graph.size()) {
            throw std::invalid_argument("TPZRenumbering: invalid element CSR offsets");
        }
    }
    if (index[index.size() - 1] != graph.size()) {
        throw std::invalid_argument("TPZRenumbering: element CSR size mismatch");
    }
    for (const auto node : graph) {
        if (node < 0 || node >= nnodes) {
            throw std::invalid_argument("TPZRenumbering: node index out of range");
        }
    }
}
}

RenumType TPZRenumbering::EffectiveScheme(RenumType type)
{
    switch (type) {
        case RenumType::EDefault:
        case RenumType::EMetis:
#ifdef PZ_USING_METIS
            return RenumType::EMetis;
#else
            if (type == RenumType::EMetis) {
                std::cout << "METIS not available, using Sloan for renumbering\n";
            }
            return RenumType::ESloan;
#endif
        case RenumType::ENone:
        case RenumType::ESloan:
        case RenumType::ECutHillMcKee:
        case RenumType::ECutHillMcKeeFast:
        case RenumType::ELegacySloan:
            return type;
        case RenumType::EBoostCuthillMcKee:
        case RenumType::EBoostCuthillMcKeeExpensive:
        case RenumType::EBoostSloan:
        case RenumType::EBoostCuthillMcKeeCompressed:
#ifdef USING_BOOST
            return type;
#else
            throw std::invalid_argument("TPZRenumbering: Boost ordering requires USING_BOOST");
#endif
    }
    throw std::invalid_argument("TPZRenumbering: invalid renumbering scheme");
}

void TPZRenumbering::Apply(TPZCompMesh& mesh, RenumType type)
{
    const auto effective = EffectiveScheme(type);
    if (effective == RenumType::ENone) return;
    const auto nnodes = mesh.NIndependentConnects();
    if (nnodes == 0) return;
    TPZStack<int64_t> graph, index;
    mesh.ComputeElGraph(graph, index);
    TPZVec<int64_t> perm, iperm;
    Resequence(nnodes, graph, index, perm, iperm, effective);
    mesh.Permute(perm);
}

void TPZRenumbering::Resequence(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                               const TPZVec<int64_t>& elgraphindex,
                               TPZVec<int64_t>& perm, TPZVec<int64_t>& iperm,
                               RenumType type)
{
    if (&perm == &iperm) {
        throw std::invalid_argument("TPZRenumbering: permutation outputs must be distinct");
    }
    const auto effective = EffectiveScheme(type);
    ValidateElementGraph(nnodes, elgraph, elgraphindex);
    TPZVec<int64_t> order(nnodes);
    if (effective == RenumType::ENone || nnodes == 0) {
        for (int64_t i = 0; i < nnodes; ++i) order[i] = i;
    } else if (effective == RenumType::ELegacySloan) {
        ResequenceLegacySloan(nnodes, elgraph, elgraphindex, order);
    } else {
        TPZManVector<int64_t> nodegraph, nodegraphindex;
        ConvertGraph(nnodes, elgraph, elgraphindex, nodegraph, nodegraphindex);
        switch (effective) {
            case RenumType::ESloan:
                ResequenceSloan(nodegraph, nodegraphindex, order);
                break;
            case RenumType::ECutHillMcKee:
            case RenumType::ECutHillMcKeeFast:
                ResequenceCuthillMcKee(nodegraph, nodegraphindex,
                                      effective == RenumType::ECutHillMcKee, order);
                break;
            case RenumType::EMetis:
                ResequenceMetis(nodegraph, nodegraphindex, order);
                break;
            default:
                ResequenceBoost(nodegraph, nodegraphindex, effective, order);
                break;
        }
    }
    if (order.size() != nnodes) {
        throw std::runtime_error("TPZRenumbering: incomplete ordering");
    }
    TPZVec<int64_t> inverse(nnodes, -1);
    for (int64_t next = 0; next < nnodes; ++next) {
        const auto old = order[next];
        if (old < 0 || old >= nnodes || inverse[old] != -1) {
            throw std::runtime_error("TPZRenumbering: ordering is not a permutation");
        }
        inverse[old] = next;
    }
    // Assign only after the complete ordering has passed validation.
    perm = inverse;
    iperm = order;
}

void TPZRenumbering::NodeToElGraph(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                                  const TPZVec<int64_t>& elgraphindex,
                                  TPZVec<int64_t>& nodetoelgraph,
                                  TPZVec<int64_t>& nodetoelgraphindex)
{
    ValidateElementGraph(nnodes, elgraph, elgraphindex);
    nodetoelgraphindex.Resize(nnodes + 1);
    nodetoelgraphindex.Fill(0);
    for (const auto node : elgraph) ++nodetoelgraphindex[node + 1];
    for (int64_t node = 0; node < nnodes; ++node) {
        nodetoelgraphindex[node + 1] += nodetoelgraphindex[node];
    }
    nodetoelgraph.Resize(elgraph.size());
    TPZVec<int64_t> position(nodetoelgraphindex);
    for (int64_t el = 0; el + 1 < elgraphindex.size(); ++el) {
        for (auto i = elgraphindex[el]; i < elgraphindex[el + 1]; ++i) {
            nodetoelgraph[position[elgraph[i]]++] = el;
        }
    }
}

void TPZRenumbering::ConvertGraph(int64_t nnodes, const TPZVec<int64_t>& elgraph,
                                 const TPZVec<int64_t>& elgraphindex,
                                 TPZManVector<int64_t>& nodegraph,
                                 TPZManVector<int64_t>& nodegraphindex)
{
    TPZVec<int64_t> nodetoelgraph, nodetoelgraphindex;
    NodeToElGraph(nnodes, elgraph, elgraphindex, nodetoelgraph, nodetoelgraphindex);
    nodegraph.Resize(0);
    nodegraphindex.Resize(nnodes + 1);
    nodegraphindex[0] = 0;
    for (int64_t node = 0; node < nnodes; ++node) {
        std::vector<int64_t> adjacent;
        for (auto i = nodetoelgraphindex[node]; i < nodetoelgraphindex[node + 1]; ++i) {
            const auto el = nodetoelgraph[i];
            for (auto j = elgraphindex[el]; j < elgraphindex[el + 1]; ++j) {
                if (elgraph[j] != node) adjacent.push_back(elgraph[j]);
            }
        }
        std::sort(adjacent.begin(), adjacent.end());
        adjacent.erase(std::unique(adjacent.begin(), adjacent.end()), adjacent.end());
        const auto first = nodegraph.size();
        nodegraph.Resize(first + adjacent.size());
        for (std::size_t i = 0; i < adjacent.size(); ++i) nodegraph[first + i] = adjacent[i];
        nodegraphindex[node + 1] = nodegraph.size();
    }
}

int64_t TPZRenumbering::ColorNodes(TPZVec<int64_t> &nodegraph, TPZVec<int64_t> &nodegraphindex, TPZVec<int> &family, TPZVec<int> &colors) {
    TPZStack<int> usedcolors;
    TPZStack<int64_t> ncolorsbyfamily;
    if (nodegraph.NElements() - 1 != family.NElements()) {
        cout << "TPZRenumbering::ColorNodes inconsistent input parameters" << std::endl;
        DebugStop();
    }
    int64_t nnodes = nodegraphindex.NElements() - 1;
    colors.Resize(nnodes);
    colors.Fill(-1);
    int current_family = 0;
    int64_t nodeshandled = 0;
    int64_t ncolors = 0;
    while (nodeshandled < nnodes) {
        int64_t nod;
        current_family = 0;
        usedcolors.Resize(0);
        for (nod = 0; nod < nnodes; nod++) {
            int64_t firstnod = nodegraphindex[nod];
            int64_t lastnod = nodegraphindex[nod + 1];
            usedcolors.Fill(-1);
            for (int64_t ind = firstnod; ind < lastnod; ind++) {
                int64_t nodcon = nodegraph[ind];
                if (family[nodcon] != current_family) continue;
                if (colors[nodcon] != -1) usedcolors[colors[nodcon]] = 1;
            }
            int64_t ic;
            for (ic = 0; ic < usedcolors.NElements(); ic++){
                if (usedcolors[ic] != 1){
                    break;
                }
            }
            if (ic == usedcolors.NElements()) {
                usedcolors.Push(1);
            }
            colors[nod] = ic;
            nodeshandled++;
        }
        ncolorsbyfamily.Push(usedcolors.NElements());
        ncolors += usedcolors.NElements();
        current_family++;
    }
    return ncolors;
}

int64_t TPZRenumbering::ColorElements(const TPZCompMesh *cmesh, const TPZVec<int64_t> &elementIndices, TPZVec<int64_t> &elementColors) {
    const int64_t n_connects = cmesh->NConnects();
    const int64_t nel = cmesh->NElements();
    const int64_t nel_to_be_colored = elementIndices.size();

    if (nel == 0 || nel_to_be_colored == 0) return 0;
    
    elementColors.Resize(nel_to_be_colored);
    elementColors.Fill(-1);
    int64_t n_colors = 0;
    int64_t next_color_initial_index = 0;
    std::function<void(int64_t,int64_t,TPZTaskGroup *)> color = [n_connects, nel_to_be_colored, &elementIndices, &elementColors, cmesh, &color, &n_colors, &next_color_initial_index](int64_t initial_index, int64_t currentColor, TPZTaskGroup *group) {
        // determines whether each connect is in an element which has this color
        TPZStack<int64_t> connects_this_color;
        bool created_new_color = false; // flag: in the case we find an uncolored element 
        // that cannot be colored with this color, we should use another color,
        // but just for the first element we find.
        for (int64_t iel = initial_index; iel < nel_to_be_colored; ++iel) {
            auto elindex = elementIndices[iel];
            // if this element hasn't been computed in a previous pass
            if (elementColors[iel] == -1) {
                auto cel = cmesh->Element(elindex);
                if (!cel) continue;
                TPZStack<int64_t> connectlist;
                cel->BuildConnectList(connectlist);
                bool skip_element = false;
                for (auto connect : connectlist) {
                    if (std::find(connects_this_color.begin(), connects_this_color.end(), connect) != connects_this_color.end()) {
                        skip_element = true;
                        break;
                    }
                }
                if (skip_element){
                    if (!created_new_color) {
                        if (group->Active() < TPZThreadPool::globalInstance().threadCount()){
                            TPZThreadPool::globalInstance().run(1, group, color, iel, n_colors++, group);
                            created_new_color = true;
                        } else {
                            if (next_color_initial_index == -1) {
                                next_color_initial_index = iel;
                            } else {
                                next_color_initial_index = std::min(next_color_initial_index, iel);
                            }
                        }
                    }
                    continue;
                }
                for (auto connect : connectlist) {
                    connects_this_color.push_back(connect);
                }
                elementColors[iel] = currentColor;
            }
        }
    };
    do {
        int64_t initial_index = next_color_initial_index;
        next_color_initial_index = -1;
        TPZTaskGroup group;
        TPZThreadPool::globalInstance().run(1, &group, color, initial_index, n_colors++, &group);
        group.Wait();
    } while (next_color_initial_index != -1);
#ifdef PZDEBUG
#define CHECK_COLORING
#ifdef CHECK_COLORING
    for (unsigned int color = 0; color < n_colors; ++color) {
        TPZManVector<bool> color_connect(n_connects, false);
        for (int64_t iel = 0; iel < nel_to_be_colored; ++iel) {
            auto elindex = elementIndices[iel];
            if (elementColors[iel] == color) {
                auto cel = cmesh->Element(elindex);
                if (!cel) DebugStop(); //colored element is not in the mesh
                TPZStack<int64_t> connectlist;
                cel->BuildConnectList(connectlist);
                for (auto connect : connectlist) {
                    if (color_connect[connect]) { //this connect is in another element of the same color
                        DebugStop();
                    }
                }
                for (auto connect : connectlist) {
                    color_connect[connect] = true;
                }
            } else if (elementColors[iel] == -1){ 
                auto cel = cmesh->Element(elindex);
                if (cel) DebugStop(); //uncolored element
            }
        }
    }
#endif
#endif
    return n_colors;
}

void TPZRenumbering::Print(const TPZVec<int64_t> &graph, const TPZVec<int64_t> &graphindex, const std::string name, std::ostream& out) {
    out << "Graph: " << name << endl;
    for (int64_t i = 0; i < graphindex.NElements() - 1; i++) {
        out << "Graph item: " << i << "\t";
        for (int64_t j = graphindex[i]; j < graphindex[i + 1]; j++) {
            if (j >= graph.NElements()) {
                out << "wrong graphindex graph.NElements = " << graph.NElements() << " i = " << i << "graphindex[i] = " << graphindex[i] << " " << graphindex[i + 1] << endl;
                break;
            } else {
                out << graph[j] << "\t";
            }
        }
        out << endl;
    }
}

#include "pzgeoel.h"
#include "pzgnode.h"
#include "pzcompel.h"

static REAL XMin(TPZGeoEl *gel, const TPZVec<REAL> &normal) {
	
	int nnode = gel->NNodes();
	REAL distmin = 1.e10;
	if(!nnode) {
		cout << "Geometric element without nodes??? \n";
		gel->Print(cout);
		return distmin;
	}
	TPZGeoNode *gn = gel->NodePtr(0);
	distmin = gn->Coord(0)*normal[0]+ gn->Coord(1)*normal[1]+ gn->Coord(2)*normal[2];
	int in;
	for(in=0; in<nnode; in++) {
		gn=gel->NodePtr(in);
		REAL dist = gn->Coord(0)*normal[0]+ gn->Coord(1)*normal[1]+ gn->Coord(2)*normal[2];
		distmin = distmin < dist ? distmin : dist;
	}
	return distmin;
	
}
void ResequenceByGeometry(TPZCompMesh *cmesh, const TPZVec<REAL> &normal) {
	
	TPZCompEl *cel;
	multimap<REAL, TPZCompEl *> elmap;
	int64_t nelem = cmesh->ElementVec().NElements();
	int64_t iel;
	for(iel=0; iel<nelem; iel++) {
		cel = cmesh->ElementVec()[iel];
		if(!cel) continue;
		TPZGeoEl *gel = cel->Reference();
		if(!gel) continue;
		REAL dist = XMin(gel,normal);
		elmap.insert(pair<REAL,TPZCompEl *>(dist,cel));
	}
	TPZVec<int64_t> Permute(cmesh->NConnects(),-1);
	multimap<REAL, TPZCompEl *>::iterator it;
	it = elmap.begin();
	int64_t iseq=0;
	while(it != elmap.end()) {
		cel = it->second;
		int nc = cel->NConnects();
		int ic;
		for(ic=0; ic<nc; ic++) {
			int64_t seqnum = cel->Connect(ic).SequenceNumber();
			if(Permute[seqnum] == -1) Permute[seqnum] = iseq++;
		}
		it++;
	}
	cmesh->Permute(Permute);
	cmesh->CleanUpUnconnectedNodes();
	
}

/**
 * Convert a traditional elgraph to an element to element graph
 */
void TPZRenumbering::ConvertToElementoToElementGraph(int64_t nnodes, const TPZVec<int64_t> &elgraph, const TPZVec<int64_t> &elgraphindex,
													 TPZVec<int64_t> &eltoelgraph, TPZVec<int> &eltoelweight, TPZVec<int64_t> &eltoelgraphindex, const TPZVec<int> &nodeweights)
{
	TPZVec<int64_t> nodegraph;
	TPZVec<int64_t> nodegraphindex;
#ifdef PZ_LOG
	if(logger.isDebugEnabled()) LOGPZ_DEBUG(logger, "before NodeToElGraph")
#endif
	NodeToElGraph(nnodes,elgraph,elgraphindex,nodegraph,nodegraphindex);
#ifdef PZ_LOG
	if(logger.isDebugEnabled()) LOGPZ_DEBUG(logger, "after NodeToElGraph")
#endif
	int64_t nelements = elgraphindex.NElements()-1;
	eltoelgraphindex.Resize(nelements+1);
	eltoelgraphindex[0] = 0;
	eltoelgraph.Resize(1000);
	eltoelweight.Resize(1000);
	int64_t iel;
	for(iel=0; iel<nelements; iel++)
	{
		map<int64_t,int> elset;
		int64_t firstnodeindex = elgraphindex[iel];
		int64_t lastnodeindex = elgraphindex[iel+1];
		int64_t nodeindex;
		for(nodeindex = firstnodeindex; nodeindex< lastnodeindex; nodeindex++)
		{
			int64_t node = elgraph[nodeindex];
			int64_t firstelindex = nodegraphindex[node];
			int64_t lastelindex = nodegraphindex[node+1];
			int64_t elindex;
			for(elindex = firstelindex; elindex < lastelindex; elindex++)
			{
				int64_t element = nodegraph[elindex];
				if(element != iel)
				{
					int nweight = 0;
					if(node < nodeweights.NElements()) nweight = nodeweights[node];
					elset[element] += nweight;
				}
			}
		}
		int64_t eltoelsize = eltoelgraph.NElements();
		if(eltoelgraphindex[iel]+elset.size() >= eltoelsize)
		{
			eltoelgraph.Resize(eltoelsize+elset.size()+1000);
			eltoelweight.Resize(eltoelgraph.NElements());
		}
		int64_t count = eltoelgraphindex[iel];
		map<int64_t,int>::iterator it;
		for(it=elset.begin(); it != elset.end(); it++,count++)
		{
			eltoelgraph[count] = it->first;
			eltoelweight[count] = it->second;
		}
		eltoelgraphindex[iel+1] = count;
	}
	eltoelgraph.Resize(eltoelgraphindex[nelements]);
	eltoelweight.Resize(eltoelgraph.NElements());
}

/**
 * Analyse the graph, find the corner nodes
 */
void TPZRenumbering::CornerEqs(int64_t nnodes, const TPZVec<int64_t>& elgraph, const TPZVec<int64_t>& elgraphindex, unsigned int mincorners, int64_t nelconsider, const std::set<int> &eligible, std::set<int> &cornernodes)
{
	
	TPZVec<int64_t> nodtoelgraphindex;
	TPZVec<int64_t> nodtoelgraph;
	int64_t sub = 0;
	
	NodeToElGraph(nnodes,elgraph,elgraphindex,nodtoelgraph,nodtoelgraphindex);
	
	int64_t nelem = elgraphindex.NElements()-1;
    if (nelconsider < 0 || nelconsider > nelem) {
        throw std::invalid_argument("TPZRenumbering: invalid number of corner elements");
    }
	int64_t element;
	for (element=0; element < nelconsider; element++) 
	{
		int64_t firstindex = elgraphindex[element];
		int64_t lastindex = elgraphindex[element+1];
		if (firstindex == lastindex) {
			continue;
		}
		TPZStack<int64_t> corners;
        std::set<int64_t> elcornernodes;
		// a vector of sets of element connections for each node
        // first key : number elements connected to the node
        // second key : pair of node and set of element indices
		std::multimap<int64_t,std::pair<int64_t,std::set<int64_t> > > connectivities;
		typedef std::multimap<int64_t,std::pair<int64_t,std::set<int64_t> > > map_type;
		int64_t ind;
		int64_t maxelcon = 0;
		for (ind=firstindex; ind<lastindex; ind++) {
			int64_t node = elgraph[ind];
			int64_t firstelind = nodtoelgraphindex[node];
			int64_t lastelind = nodtoelgraphindex[node+1];
			std::set<int64_t> elcon;
			elcon.insert(&nodtoelgraph[firstelind],(&nodtoelgraph[lastelind-1])+1);
			maxelcon = maxelcon < elcon.size() ? elcon.size() : maxelcon;
			connectivities.insert(map_type::value_type(elcon.size(), std::pair<int64_t, std::set<int64_t> >(node,elcon)));
		}
		
		map_type::reverse_iterator it = connectivities.rbegin();		
		// put all nodes with maximum connectivities on the stack
		int64_t maxconnect = it->first;
		std::pair<map_type::const_iterator, map_type::const_iterator> p = connectivities.equal_range(it->first);
		map_type::const_iterator ithead;
		for (ithead = p.first; ithead != p.second; ithead++) 
		{
            int64_t seqnum = ithead->second.first;
            if (eligible.find(seqnum) != eligible.end()) {
                corners.Push(seqnum);
                cornernodes.insert(seqnum);
                elcornernodes.insert(seqnum);
            }
		}
#ifdef PZ_LOG
        {
            std::stringstream sout;
            sout << "Element " << element << " First stage corner nodes " << corners;
			if (logger.isDebugEnabled())
			{
				LOGPZ_DEBUG(logger, sout.str())
			}
        }
#endif
		// look the included sets
		map_type::iterator itf = connectivities.begin();		
		for (itf=connectivities.begin(); itf != connectivities.end(); itf++)
		{
			map_type::reverse_iterator it = connectivities.rbegin();
			while (it!=connectivities.rend() && it->first > itf->first)
			{
				std::set<int64_t>::iterator smallsetbeg, smallsetend, largesetbeg, largesetend;
				smallsetbeg = itf->second.second.begin();
				smallsetend = itf->second.second.end();
				largesetbeg = it->second.second.begin();
				largesetend = it->second.second.end();
				
				if (includes(largesetbeg,largesetend,smallsetbeg,smallsetend)) {
					break;
				}
				it++;
			}
			// the set is not included in any
			// we allready put the maxconnect nodes on the stack
			if (it != connectivities.rend() && it->first == itf->first && it->first != maxconnect) {
                int64_t seqnum = itf->second.first;
                if (eligible.find(seqnum) != eligible.end()) 
                {
                    corners.Push(seqnum);
                    cornernodes.insert(seqnum);
                    elcornernodes.insert(seqnum);
                }
			}
		}
#ifdef PZ_LOG
        {
            std::stringstream sout;
            sout << "Element " << element << " cornernodes.size " << elcornernodes.size() << " Second stage corner nodes " << corners;
			if (logger.isDebugEnabled())
			{
				LOGPZ_DEBUG(logger, sout.str())
			}
        }
#endif
		if (elcornernodes.size() < mincorners) {
			it = connectivities.rbegin();
			int64_t numelconnected = it->first-1;
			int64_t ncorners = corners.NElements();
			while (numelconnected > 1 && ncorners < mincorners) {
				std::pair<map_type::const_iterator, map_type::const_iterator> p = connectivities.equal_range(numelconnected);
				map_type::const_iterator ithead;
				for (ithead = p.first; ithead != p.second; ithead++) 
				{
                    int64_t seqnum = ithead->second.first;
                    if (eligible.find(seqnum) != eligible.end()) 
                    {
                        corners.Push(seqnum);
                        cornernodes.insert(seqnum);
                        elcornernodes.insert(seqnum);
                    }
					ncorners = elcornernodes.size();
				}
				numelconnected--;
			}
		}
		int64_t ieq;
		for (ieq=0; ieq<corners.NElements(); ieq++) {
			if (cornernodes.find(corners[ieq]) == cornernodes.end()) {
				DebugStop();
			}
		}
#ifdef PZ_LOG
        {
            std::stringstream sout;
            sout << "Element " << element << " sub " << sub << " Final stage corner nodes " << corners;
			if (logger.isDebugEnabled())
			{
				LOGPZ_DEBUG(logger, sout.str())
			}
        }
#endif
		
		sub++;
	}
}

/**
        Group the elements in sets and print the result graphically
 */
void TPZRenumbering::PlotElementGroups(const std::string &filename, TPZCompMesh *cmesh)
{
    if (!cmesh) throw std::invalid_argument("TPZRenumbering: null mesh");
    TPZStack<int64_t> elgraph, elgraphindex;
    cmesh->ComputeElGraph(elgraph, elgraphindex);
    TPZVec<int64_t> eltoelgraph, eltoelgraphindex;
    TPZVec<int> eltoelweight;
    ConvertToElementoToElementGraph(cmesh->NIndependentConnects(), elgraph, elgraphindex, eltoelgraph, eltoelweight, eltoelgraphindex);
    Print(eltoelgraph,eltoelgraphindex,"EltoEl");
    
    TPZVec<int> elgroup(cmesh->NElements(),-1);
    TPZVec<REAL> elgroupR(cmesh->NElements(),-1.);
    TPZVec<int> elacounted(cmesh->NElements(),0);
    int count = 0;
    for (int64_t el = 0; el< eltoelgraphindex.size()-1; el++) {
        std::set<int64_t> elcheck;
        if(elgroup[el] == -1)
        {
            int64_t first = eltoelgraphindex[el];
            int64_t last = eltoelgraphindex[el+1];
            if(first == last) continue;
            elgroup[el] = count;
            elgroupR[el] = count;
            elcheck.insert(eltoelgraph.begin() + first, eltoelgraph.begin() + last);
            while (elcheck.size()) {
                for(auto it : elcheck) if(elgroup[it] == -1) elgroup[it] = count;
                std::set<int64_t> other;
                for(auto it : elcheck)
                {
                    int64_t first = eltoelgraphindex[it];
                    int64_t last = eltoelgraphindex[it+1];
                    for(int64_t ind = first; ind < last; ind++)
                    {
                        int64_t elconnect = eltoelgraph[ind];
                        int prevelgroup = elgroup[elconnect];
                        if(prevelgroup != -1 && prevelgroup != count)
                        {
                            std::cout << " prev el group " << prevelgroup << " count " << count << std::endl;
                        }
                        if(elgroup[elconnect] == -1) other.insert(elconnect);
                        elgroupR[elconnect] = count;
                        elgroup[elconnect] = count;
                    }
                }
                elcheck = other;
            }
            count++;
        }
    }
    /** @brief Generate an output of all geometric elements that have a computational counterpart to VTK */
//    static void PrintCMeshVTK(TPZCompMesh *cmesh, std::ofstream &file, TPZVec<REAL> &elData, std::string dataName);
    std::ofstream file(filename);
    TPZVTKGeoMesh::PrintCMeshVTK(cmesh, file, elgroupR,"elgroup");
}
