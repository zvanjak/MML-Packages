#include <mml_ext/algorithms/GraphAlg.h>
#include <mml/base/Vector/VectorTypes3D.h>

#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace MML;

namespace
{
	///////////////////////////////////////////////////////////////////////////
	// Recipe 24: Graph algorithms
	///////////////////////////////////////////////////////////////////////////

	template<typename V, typename E>
	std::string GraphPathNames(const Graph<V, E>& graph, const std::vector<size_t>& path)
	{
		std::ostringstream text;
		for (size_t i = 0; i < path.size(); ++i) {
			if (i > 0) text << " -> ";
			text << graph.vertexData(path[i]);
		}
		return text.str();
	}

	std::string GraphIndices(const std::vector<size_t>& indices)
	{
		std::ostringstream text;
		text << "[";
		for (size_t i = 0; i < indices.size(); ++i) {
			if (i > 0) text << ", ";
			text << indices[i];
		}
		text << "]";
		return text.str();
	}

	// 24.1 Build, traverse, and inspect a graph
	void Cookbook_Recipe24_1_TraversalAndComponents(std::ostream& out)
	{
		Graph<std::string> network(Graph<std::string>::Type::Undirected);
		for (const char* name : { "A", "B", "C", "D", "E", "F" })
			network.addVertex(name);
		network.addEdge(0, 1);
		network.addEdge(1, 2);
		network.addEdge(0, 2);
		network.addEdge(3, 4);

		auto bfs = BFS(network, 0);
		auto dfs = DFS(network, 0);
		auto components = ConnectedComponents(network);

		out << "  [24.1] BFS = " << GraphPathNames(network, bfs.visitOrder)
		    << ", DFS = " << GraphPathNames(network, dfs.visitOrder)
		    << ", connected components = " << components.numComponents << "\n";
	}

	// 24.2 Find best routes with BFS, Dijkstra, and A*
	void Cookbook_Recipe24_2_BestRoutes(std::ostream& out)
	{
		Graph<std::string> roads(Graph<std::string>::Type::Undirected);
		for (const char* name : { "Depot", "Museum", "Park", "Station", "Harbor" })
			roads.addVertex(name);
		roads.addEdge(0, 1, 2.0);
		roads.addEdge(0, 2, 4.0);
		roads.addEdge(1, 2, 1.0);
		roads.addEdge(1, 3, 5.0);
		roads.addEdge(2, 3, 1.5);
		roads.addEdge(3, 4, 2.0);
		roads.addEdge(2, 4, 6.0);

		std::vector<Vec3Cart> position{
			{0, 0, 0}, {2, 0, 0}, {2, 1, 0}, {3, 2, 0}, {5, 2, 0}
		};
		auto heuristic = [&](size_t vertex, size_t target) {
			return (position[target] - position[vertex]).NormL2();
		};

		auto hops = ShortestPathUnweighted(roads, 0, 4);
		auto dijkstra = DijkstraPath(roads, 0, 4);
		auto astar = AStarPath(roads, 0, 4, heuristic);

		out << "  [24.2] fewest hops: " << GraphPathNames(roads, hops.path)
		    << "; shortest weighted route: " << GraphPathNames(roads, dijkstra.path)
		    << " (" << dijkstra.totalWeight << "), A* explored " << astar.nodesExplored << " nodes\n";
	}

	// 24.3 Schedule dependent tasks and find the critical path
	void Cookbook_Recipe24_3_DAGScheduling(std::ostream& out)
	{
		Graph<std::string> project(Graph<std::string>::Type::Directed);
		for (const char* task : { "Start", "Design", "Procure", "Build", "Test", "Deploy" })
			project.addVertex(task);
		project.addEdge(0, 1, 3.0);
		project.addEdge(0, 2, 2.0);
		project.addEdge(1, 3, 5.0);
		project.addEdge(2, 3, 4.0);
		project.addEdge(3, 4, 2.0);
		project.addEdge(4, 5, 1.0);

		auto order = TopologicalSort(project);
		auto critical = LongestPathDAG(project, 0);
		Graph<std::string> invalid = project;
		invalid.addEdge(5, 1);
		auto cycle = FindCycle(invalid);

		out << "  [24.3] topological order: " << GraphPathNames(project, order.order)
		    << "; critical path: " << GraphPathNames(project, critical.pathTo(5))
		    << " (duration " << critical.distance[5] << "), added back-edge cycle = "
		    << std::boolalpha << cycle.hasCycle << "\n";
	}

	// 24.4 Design the cheapest connected network
	void Cookbook_Recipe24_4_MinimumSpanningTree(std::ostream& out)
	{
		Graph<std::string> sites(Graph<std::string>::Type::Undirected);
		for (const char* site : { "A", "B", "C", "D", "E" })
			sites.addVertex(site);
		sites.addEdge(0, 1, 4.0);
		sites.addEdge(0, 2, 2.0);
		sites.addEdge(1, 2, 1.0);
		sites.addEdge(1, 3, 5.0);
		sites.addEdge(2, 3, 8.0);
		sites.addEdge(2, 4, 10.0);
		sites.addEdge(3, 4, 2.0);

		auto kruskal = Kruskal(sites);
		auto prim = Prim(sites);

		out << "  [24.4] cheapest network = " << kruskal.totalWeight
		    << " using " << kruskal.edges.size() << " edges; Prim agrees = "
		    << (std::abs(prim.totalWeight - kruskal.totalWeight) < 1e-12) << "\n";
	}

	// 24.5 Find single points of failure
	void Cookbook_Recipe24_5_NetworkResilience(std::ostream& out)
	{
		Graph<std::string> routers(Graph<std::string>::Type::Undirected);
		for (const char* router : { "A", "B", "C", "D", "E", "F" })
			routers.addVertex(router);
		routers.addEdge(0, 1);
		routers.addEdge(1, 2);
		routers.addEdge(2, 0); // resilient triangle
		routers.addEdge(1, 3); // bridge to second region
		routers.addEdge(3, 4);
		routers.addEdge(4, 5);
		routers.addEdge(5, 3); // resilient triangle

		auto resilience = UndirectedConnectivity(routers);

		out << "  [24.5] articulation routers = " << GraphIndices(resilience.articulationPoints)
		    << ", bridges = " << resilience.bridges.size()
		    << ", biconnected regions = " << resilience.biconnectedComponents.size() << "\n";
	}

	// 24.6 Detect cycles and strongly connected subsystems
	void Cookbook_Recipe24_6_StrongComponents(std::ostream& out)
	{
		Graph<std::string> services(Graph<std::string>::Type::Directed);
		for (const char* service : { "API", "Auth", "Users", "Billing", "Email", "Audit" })
			services.addVertex(service);
		services.addEdge(0, 1);
		services.addEdge(1, 2);
		services.addEdge(2, 0); // mutually dependent subsystem
		services.addEdge(2, 3);
		services.addEdge(3, 4);
		services.addEdge(4, 3); // second SCC
		services.addEdge(4, 5);

		auto cycle = FindCycle(services);
		auto components = CondensationDAG(services);

		out << "  [24.6] cycle = " << GraphPathNames(services, cycle.cycle)
		    << ", SCCs = " << components.numComponents
		    << ", condensation edges = " << components.condensationEdges.size() << "\n";
	}

	// 24.7 Calculate maximum throughput and bottleneck cut
	void Cookbook_Recipe24_7_MaxFlowMinCut(std::ostream& out)
	{
		Graph<std::string> pipes(Graph<std::string>::Type::Directed);
		for (const char* node : { "Source", "A", "B", "C", "D", "Sink" })
			pipes.addVertex(node);
		pipes.addEdge(0, 1, 16);
		pipes.addEdge(0, 2, 13);
		pipes.addEdge(1, 2, 10);
		pipes.addEdge(2, 1, 4);
		pipes.addEdge(1, 3, 12);
		pipes.addEdge(2, 4, 14);
		pipes.addEdge(3, 2, 9);
		pipes.addEdge(4, 3, 7);
		pipes.addEdge(3, 5, 20);
		pipes.addEdge(4, 5, 4);

		auto flow = Dinic(pipes, 0, 5);

		out << "  [24.7] maximum flow = " << flow.maxFlow
		    << ", minimum cut has " << flow.cutEdges.size() << " edges; source side = "
		    << GraphIndices(flow.sourceSide) << "\n";
	}

	// 24.8 Assign jobs to workers with bipartite matching
	void Cookbook_Recipe24_8_BipartiteMatching(std::ostream& out)
	{
		Graph<std::string> assignments(Graph<std::string>::Type::Undirected);
		for (const char* name : { "Ana", "Bo", "Cy", "Weld", "Inspect", "Pack" })
			assignments.addVertex(name);
		assignments.addEdge(0, 3);
		assignments.addEdge(0, 4);
		assignments.addEdge(1, 3);
		assignments.addEdge(1, 5);
		assignments.addEdge(2, 4);
		assignments.addEdge(2, 5);

		auto matching = HopcroftKarp(assignments, std::vector<size_t>{ 0, 1, 2 });

		out << "  [24.8] assigned " << matching.cardinality << " workers:";
		for (const auto& [worker, job] : matching.matching)
			out << " " << assignments.vertexData(worker) << "->" << assignments.vertexData(job);
		out << "\n";
	}

	void Cookbook_Recipe24_GraphAlgorithms(std::ostream& out)
	{
		Cookbook_Recipe24_1_TraversalAndComponents(out);
		Cookbook_Recipe24_2_BestRoutes(out);
		Cookbook_Recipe24_3_DAGScheduling(out);
		Cookbook_Recipe24_4_MinimumSpanningTree(out);
		Cookbook_Recipe24_5_NetworkResilience(out);
		Cookbook_Recipe24_6_StrongComponents(out);
		Cookbook_Recipe24_7_MaxFlowMinCut(out);
		Cookbook_Recipe24_8_BipartiteMatching(out);
	}

}

void Docs_Demo_GraphCookbook()
{
	Cookbook_Recipe24_GraphAlgorithms(std::cout);
}
