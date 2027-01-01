# Graph Cookbook

Link `MML_Ext` and run `MML_Ext_DocsApp --graphs` for all eight recipes.

    - [24.1 Build, traverse, and inspect a graph](#241-build-traverse-and-inspect-a-graph)
    - [24.2 Find the best route](#242-find-the-best-route)
    - [24.3 Schedule dependent tasks and find the critical path](#243-schedule-dependent-tasks-and-find-the-critical-path)
    - [24.4 Design the cheapest connected network](#244-design-the-cheapest-connected-network)
    - [24.5 Find single points of failure](#245-find-single-points-of-failure)
    - [24.6 Analyze cycles and strongly connected subsystems](#246-analyze-cycles-and-strongly-connected-subsystems)
    - [24.7 Calculate maximum throughput and the bottleneck cut](#247-calculate-maximum-throughput-and-the-bottleneck-cut)
    - [24.8 Assign jobs to workers](#248-assign-jobs-to-workers)

## Recipe 24: Graph algorithms

`Graph<V,E>` in `<mml_ext/base/Graph.h>` stores optional vertex payloads and edge weights in an
adjacency list. The aggregate `<mml_ext/algorithms/GraphAlg.h>` provides traversal, paths, structure,
spanning-tree, flow, cut, and matching algorithms. Vertices are addressed by zero-based indices.

### 24.1 Build, traverse, and inspect a graph

**Problem:** discover which machines are reachable in a network containing three disconnected
regions.

```cpp
#include <mml_ext/algorithms/GraphAlg.h>

Graph<std::string> network(Graph<std::string>::Type::Undirected);
for (const char* name : { "A", "B", "C", "D", "E", "F" })
    network.addVertex(name);
network.addEdge(0, 1);
network.addEdge(1, 2);
network.addEdge(0, 2);
network.addEdge(3, 4);

auto bfs = BFS(network, 0);                   // visit order A, B, C
auto dfs = DFS(network, 0);                   // depth-first traversal tree
auto components = ConnectedComponents(network); // 3 components
```

BFS distances are edge counts and its parent array reconstructs minimum-hop paths. DFS is useful
for structural exploration. Both visit only the component reachable from the chosen start.

### 24.2 Find the best route

**Problem:** compare “fewest road segments” with “shortest total distance” between a depot and
harbor. An A* heuristic uses straight-line coordinates to guide the weighted search.

```cpp
Graph<std::string> roads(Graph<std::string>::Type::Undirected);
for (const char* name : { "Depot", "Museum", "Park", "Station", "Harbor" })
    roads.addVertex(name);
roads.addEdge(0, 1, 2.0); roads.addEdge(0, 2, 4.0);
roads.addEdge(1, 2, 1.0); roads.addEdge(1, 3, 5.0);
roads.addEdge(2, 3, 1.5); roads.addEdge(3, 4, 2.0);
roads.addEdge(2, 4, 6.0);

auto hops = ShortestPathUnweighted(roads, 0, 4); // Depot -> Park -> Harbor
auto route = DijkstraPath(roads, 0, 4);           // weight 6.5

std::vector<Vec3Cart> position{{0,0,0}, {2,0,0}, {2,1,0}, {3,2,0}, {5,2,0}};
auto heuristic = [&](size_t v, size_t target) {
    return (position[target] - position[v]).NormL2();
};
auto guided = AStarPath(roads, 0, 4, heuristic);
```

Dijkstra and A* require nonnegative weights. A* remains optimal only when its heuristic never
overestimates the remaining cost. Use Bellman–Ford for negative edges and negative-cycle detection.

### 24.3 Schedule dependent tasks and find the critical path

**Problem:** order tasks subject to prerequisites and identify the dependency chain that determines
the earliest completion time.

```cpp
Graph<std::string> project(Graph<std::string>::Type::Directed);
for (const char* task : { "Start", "Design", "Procure", "Build", "Test", "Deploy" })
    project.addVertex(task);
project.addEdge(0, 1, 3.0); project.addEdge(0, 2, 2.0);
project.addEdge(1, 3, 5.0); project.addEdge(2, 3, 4.0);
project.addEdge(3, 4, 2.0); project.addEdge(4, 5, 1.0);

auto order = TopologicalSort(project);
auto critical = LongestPathDAG(project, 0);
auto criticalPath = critical.pathTo(5); // Start, Design, Build, Test, Deploy
// critical.distance[5] = 11
```

Topological order is generally not unique. `TopologicalSort` and `LongestPathDAG` report cycle
failure instead of returning a misleading schedule; `FindCycle` extracts an example cycle.

### 24.4 Design the cheapest connected network

**Problem:** connect five sites using the minimum total cable length.

```cpp
Graph<std::string> sites(Graph<std::string>::Type::Undirected);
for (const char* site : { "A", "B", "C", "D", "E" }) sites.addVertex(site);
sites.addEdge(0,1,4); sites.addEdge(0,2,2); sites.addEdge(1,2,1);
sites.addEdge(1,3,5); sites.addEdge(2,3,8); sites.addEdge(2,4,10);
sites.addEdge(3,4,2);

auto kruskal = Kruskal(sites);
auto prim = Prim(sites);
// Both return 4 edges with total weight 10
```

An MST minimizes total network cost, not the route between every pair. A disconnected input returns
a minimum spanning forest with `isComplete == false` and `DisconnectedGraph` status.

### 24.5 Find single points of failure

**Problem:** identify routers and links whose removal disconnects a network.

```cpp
Graph<std::string> routers(Graph<std::string>::Type::Undirected);
for (const char* name : { "A", "B", "C", "D", "E", "F" }) routers.addVertex(name);
routers.addEdge(0,1); routers.addEdge(1,2); routers.addEdge(2,0); // triangle
routers.addEdge(1,3);                                           // bridge
routers.addEdge(3,4); routers.addEdge(4,5); routers.addEdge(5,3); // triangle

auto resilience = UndirectedConnectivity(routers);
// articulationPoints = {1,3}; bridges = {{1,3}}; 3 biconnected regions
```

Articulation points are critical vertices; bridges are critical links. Inside a biconnected
component no single vertex failure disconnects the remaining vertices.

### 24.6 Analyze cycles and strongly connected subsystems

**Problem:** find circular dependencies and groups of services that can all reach one another.

```cpp
Graph<std::string> services(Graph<std::string>::Type::Directed);
for (const char* name : { "API", "Auth", "Users", "Billing", "Email", "Audit" })
    services.addVertex(name);
services.addEdge(0,1); services.addEdge(1,2); services.addEdge(2,0);
services.addEdge(2,3); services.addEdge(3,4); services.addEdge(4,3);
services.addEdge(4,5);

auto cycle = FindCycle(services);                    // API -> Auth -> Users -> API
auto scc = StronglyConnectedComponents(services);    // 3 SCCs
auto condensation = CondensationDAG(services);       // acyclic component graph
```

Collapsing each strongly connected component produces a DAG, which is often the useful high-level
view of a dependency, call, or state-transition graph.

### 24.7 Calculate maximum throughput and the bottleneck cut

**Problem:** find maximum pipe throughput and the saturated boundary that limits it.

```cpp
Graph<std::string> pipes(Graph<std::string>::Type::Directed);
for (const char* name : { "Source", "A", "B", "C", "D", "Sink" })
    pipes.addVertex(name);
pipes.addEdge(0,1,16); pipes.addEdge(0,2,13); pipes.addEdge(1,2,10);
pipes.addEdge(2,1,4);  pipes.addEdge(1,3,12); pipes.addEdge(2,4,14);
pipes.addEdge(3,2,9);  pipes.addEdge(4,3,7);  pipes.addEdge(3,5,20);
pipes.addEdge(4,5,4);

auto flow = Dinic(pipes, 0, 5);
// flow.maxFlow = 23; cutEdges is a minimum-capacity source/sink cut
```

Flow algorithms interpret weights as nonnegative capacities and require a directed graph. Dinic is
the faster general choice; `EdmondsKarp` is a simpler alternative with the same result structure.

### 24.8 Assign jobs to workers

**Problem:** assign as many workers as possible to compatible jobs, with each worker and job used
at most once.

```cpp
Graph<std::string> assignments(Graph<std::string>::Type::Undirected);
for (const char* name : { "Ana", "Bo", "Cy", "Weld", "Inspect", "Pack" })
    assignments.addVertex(name);
assignments.addEdge(0,3); assignments.addEdge(0,4);
assignments.addEdge(1,3); assignments.addEdge(1,5);
assignments.addEdge(2,4); assignments.addEdge(2,5);

auto matching = HopcroftKarp(assignments, std::vector<size_t>{0,1,2});
// cardinality = 3: every worker receives a compatible job
```

The explicit partition removes ambiguity about which vertices represent workers. Every edge must
cross the bipartition; invalid same-side edges return `GraphTypeMismatch`.

**Notes**

- Undirected edges appear in both adjacency lists but `numEdges()` counts each edge once.
- Duplicate edges and disallowed self-loops throw; self-loops can be enabled at construction.
- Check `succeeded()`, `graphStatus`, and algorithm-specific flags such as `found`, `isDAG`, or
  `isComplete` before consuming a result.
- `toAdjacencyMatrix()`, `toLaplacianMatrix()`, and `toNormalizedLaplacian()` connect graph
  structure to MML's matrix and eigensolver tools for later spectral analysis.
- Runnable version: `Cookbook_Recipe24_GraphAlgorithms()` in
  [docs_demo_graph_cookbook.cpp](../../docs_demos/mml_ext/docs_demo_graph_cookbook.cpp).

---

