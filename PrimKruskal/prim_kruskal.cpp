// Minimum spanning trees — the algorithms of Prim and Kruskal — data structures lab
//
// For an undirected graph with costs on its edges, the program computes a minimum spanning
// tree (MST), that is, n-1 edges that connect all the vertices and have the smallest
// possible total cost. If the graph is not connected, the result is a forest: one tree for
// each component. There are four variants:
//   - Prim with an array: a linear scan finds the minimum, O(n^2+m), good for dense graphs;
//   - Prim with an indexed min-heap: O(m log n), good for sparse graphs;
//   - Kruskal with disjoint sets (union-find): O(m log m);
//   - Kruskal with labels, the idea of the ADS repository: O(m log m + n^2).
//
// Costs may be negative: neither algorithm adds costs along a path.
//
// Graph file: n and m on the first line, then m lines "u v c", the edge between u and v of
// cost c. Vertices are numbered from 1 to n; numbering 0..n-1 is accepted too. Lines that
// start with # are comments. The file cost.txt of the repository is accepted as well.
//
// Compile: g++ -std=c++11 -O2 -Wall -Wextra -o mst mst_en.cpp
// Run:     ./mst   or   ./mst cost.txt

#include <algorithm>
#include <cerrno>
#include <chrono>
#include <climits>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

typedef long long Cost;
const Cost INF = LLONG_MAX / 4;
const int MAX_COST = 1000000000;
const int MAX_N = 2000000;
const int MAX_M = 5000000;

struct Edge { int u, v, cost; };
struct Arc { int to, cost; };

struct Graph {
    int n = 0;
    int base = 1;
    std::string note;
    std::vector<Edge> edges;
    std::vector<std::vector<Arc>> adj;

    void reset(int vertices, int numbering) {
        n = vertices;
        base = numbering;
        note.clear();
        edges.clear();
        adj.assign(n, std::vector<Arc>());
    }

    void add(int u, int v, int c) {
        edges.push_back(Edge{u, v, c});
        adj[u].push_back(Arc{v, c});
        adj[v].push_back(Arc{u, c});
    }

    int m() const { return static_cast<int>(edges.size()); }
    int label(int v) const { return v + base; }
};

struct Mst {
    std::vector<Edge> edges;
    Cost total = 0;
    int components = 0;
    long long examined = 0;
    long long updates = 0;
};

// ==================== 1. PRIM (ARRAY IMPLEMENTATION) ====================
static Mst primArray(const Graph& g, int root) {
    const int n = g.n;
    std::vector<Cost> key(n, INF);
    std::vector<int> parent(n, -1);
    std::vector<char> inTree(n, 0);
    Mst r;

    key[root] = 0;

    for (int step = 0; step < n; step++) {
        int u = -1;
        for (int v = 0; v < n; v++)
            if (!inTree[v] && (u < 0 || key[v] < key[u])) u = v;

        if (u < 0 || key[u] == INF) break;

        inTree[u] = 1;

        if (parent[u] >= 0) {
            r.edges.push_back(Edge{parent[u], u, static_cast<int>(key[u])});
            r.total += key[u];
        } else {
            r.components++;
        }

        for (const Arc& a : g.adj[u]) {
            r.examined++;
            if (!inTree[a.to] && a.cost < key[a.to]) {
                key[a.to] = a.cost;
                parent[a.to] = u;
                r.updates++;
            }
        }
    }

    return r;
}

// ==================== 2. PRIM (INDEXED MIN-HEAP IMPLEMENTATION) ====================
struct MinHeap {
    const std::vector<Cost>& key;
    std::vector<int> a, pos;

    MinHeap(const std::vector<Cost>& k, int n) : key(k), pos(n, -1) {}

    bool empty() const { return a.empty(); }
    bool has(int v) const { return pos[v] >= 0; }
    void put(int i, int v) { a[i] = v; pos[v] = i; }

    void up(int i) {
        int v = a[i];
        while (i > 0) {
            int p = (i - 1) / 2;
            if (key[a[p]] <= key[v]) break;
            put(i, a[p]);
            i = p;
        }
        put(i, v);
    }

    void down(int i) {
        int v = a[i], size = static_cast<int>(a.size());
        for (;;) {
            int c = 2 * i + 1;
            if (c >= size) break;
            if (c + 1 < size && key[a[c + 1]] < key[a[c]]) c++;
            if (key[v] <= key[a[c]]) break;
            put(i, a[c]);
            i = c;
        }
        put(i, v);
    }

    void push(int v) {
        a.push_back(v);
        pos[v] = static_cast<int>(a.size()) - 1;
        up(pos[v]);
    }

    void decrease(int v) { up(pos[v]); }

    int pop() {
        int top = a[0], last = a.back();
        a.pop_back();
        pos[top] = -1;
        if (!a.empty()) {
            put(0, last);
            down(0);
        }
        return top;
    }
};

static Mst primHeap(const Graph& g, int root) {
    const int n = g.n;
    std::vector<Cost> key(n, INF);
    std::vector<int> parent(n, -1);
    std::vector<char> inTree(n, 0);
    MinHeap heap(key, n);
    Mst r;

    for (int i = -1; i < n; i++) {
        int s = i < 0 ? root : i;
        if (inTree[s]) continue;
        r.components++;
        key[s] = 0;
        heap.push(s);

        while (!heap.empty()) {
            int u = heap.pop();
            inTree[u] = 1;

            if (parent[u] >= 0) {
                r.edges.push_back(Edge{parent[u], u, static_cast<int>(key[u])});
                r.total += key[u];
            }

            for (const Arc& a : g.adj[u]) {
                r.examined++;
                if (!inTree[a.to] && a.cost < key[a.to]) {
                    key[a.to] = a.cost;
                    parent[a.to] = u;
                    r.updates++;
                    if (heap.has(a.to)) heap.decrease(a.to);
                    else heap.push(a.to);
                }
            }
        }
    }

    return r;
}

// ==================== 3. KRUSKAL (DISJOINT SETS IMPLEMENTATION) ====================
struct DisjointSets {
    std::vector<int> parent, rank;

    explicit DisjointSets(int n) : parent(n), rank(n, 0) {
        std::iota(parent.begin(), parent.end(), 0);
    }

    int find(int x) {
        if (parent[x] != x) parent[x] = find(parent[x]);
        return parent[x];
    }

    void unite(int a, int b) {
        a = find(a);
        b = find(b);
        if (a != b) {
            if (rank[a] < rank[b]) std::swap(a, b);
            parent[b] = a;
            if (rank[a] == rank[b]) rank[a]++;
        }
    }
};

static std::vector<int> sortedEdges(const Graph& g) {
    std::vector<int> order(g.edges.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&g](int x, int y) {
        return g.edges[x].cost < g.edges[y].cost;
    });
    return order;
}

static Mst kruskal(const Graph& g) {
    DisjointSets sets(g.n);
    Mst r;

    for (int i : sortedEdges(g)) {
        const Edge& e = g.edges[i];
        r.examined++;
        int a = sets.find(e.u), b = sets.find(e.v);
        if (a == b) continue;

        sets.unite(a, b);
        r.edges.push_back(e);
        r.total += e.cost;
        r.updates++;

        if (static_cast<int>(r.edges.size()) == g.n - 1) break;
    }

    r.components = g.n - static_cast<int>(r.edges.size());
    return r;
}

// ==================== 4. KRUSKAL (LABELS IMPLEMENTATION) ====================
static Mst kruskalLabels(const Graph& g) {
    std::vector<int> L(g.n);
    std::iota(L.begin(), L.end(), 0);
    Mst r;

    for (int i : sortedEdges(g)) {
        const Edge& e = g.edges[i];
        r.examined++;
        if (L[e.u] == L[e.v]) continue;

        int x = L[e.v], y = L[e.u];
        for (int v = 0; v < g.n; v++)
            if (L[v] == x) L[v] = y;

        r.edges.push_back(e);
        r.total += e.cost;
        r.updates++;

        if (static_cast<int>(r.edges.size()) == g.n - 1) break;
    }

    r.components = g.n - static_cast<int>(r.edges.size());
    return r;
}

// ==================== FILE I/O & PARSING ====================
static std::string plural(long long n, const char* one, const char* many) {
    if (n == 1) return std::string("1 ") + one;
    return std::to_string(n) + " " + many;
}

static bool isSep(char c) {
    return c == ' ' || c == '\t' || c == ',' || c == ';' || c == '\r';
}

static bool parseNums(const std::string& line, std::vector<long long>& out) {
    out.clear();
    size_t i = 0;
    while (i < line.size()) {
        if (isSep(line[i])) { i++; continue; }
        size_t j = i;
        while (j < line.size() && !isSep(line[j])) j++;
        std::string tok = line.substr(i, j - i);
        errno = 0;
        char* end = nullptr;
        long long v = std::strtoll(tok.c_str(), &end, 10);
        if (*end != '\0' || errno == ERANGE) return false;
        out.push_back(v);
        i = j;
    }
    return true;
}

static bool blankOrComment(const std::string& line) {
    for (char c : line) {
        if (c == '#') return true;
        if (!isSep(c)) return false;
    }
    return true;
}

static bool loadGraph(const std::string& file, Graph& g, std::string& err) {
    std::ifstream in(file);
    if (!in) { err = "the file cannot be opened"; return false; }

    std::string line;
    std::vector<long long> v, eu, ev, ec;
    long long n = -1, m = -1, low = LLONG_MAX;
    std::vector<int> lineOf;

    for (int nr = 1; std::getline(in, line); nr++) {
        if (blankOrComment(line)) continue;

        std::string where = "line " + std::to_string(nr) + ": ";

        if (!parseNums(line, v)) { err = where + "whole numbers were expected"; return false; }
        if (n < 0) {
            if (v.size() == 1) {
                n = v[0];
                if (!std::getline(in, line) || !parseNums(line, v) || v.size() != 1) {
                    err = "n must be followed by m";
                    return false;
                }
                nr++;
                m = v[0];
            } else if (v.size() == 2) {
                n = v[0];
                m = v[1];
            } else {
                err = where + "the first line must contain n and m";
                return false;
            }

            if (n < 1 || n > MAX_N) {
                err = "n must be between 1 and " + std::to_string(MAX_N);
                return false;
            }
            if (m < 0 || m > MAX_M) {
                err = "m must be between 0 and " + std::to_string(MAX_M);
                return false;
            }
            continue;
        }

        if (static_cast<long long>(eu.size()) == m) {
            err = where + "the file has more than m edges";
            return false;
        }

        if (v.size() != 3) { err = where + "an edge has the form: u v c"; return false; }

        if (v[2] < -MAX_COST || v[2] > MAX_COST) {
            err = where + "the cost must be between -10^9 and 10^9";
            return false;
        }

        if (v[0] == v[1]) { err = where + "the edge connects a vertex to itself"; return false; }

        eu.push_back(v[0]);
        ev.push_back(v[1]);
        ec.push_back(v[2]);
        lineOf.push_back(nr);
        low = std::min(low, std::min(v[0], v[1]));
    }

    if (n < 0) { err = "the file is empty"; return false; }

    if (static_cast<long long>(eu.size()) != m) {
        err = "the file has " +
              plural(static_cast<long long>(eu.size()), "edge", "edges") +
              " instead of " + std::to_string(m);
        return false;
    }

    int base = low == 0 ? 0 : 1;
    g.reset(static_cast<int>(n), base);

    for (size_t i = 0; i < eu.size(); i++) {
        if (eu[i] < base || eu[i] >= base + n || ev[i] < base || ev[i] >= base + n) {
            err = "line " + std::to_string(lineOf[i]) + ": vertices must be between " +
                  std::to_string(base) + " and " + std::to_string(base + n - 1);
            return false;
        }
        g.add(static_cast<int>(eu[i] - base), static_cast<int>(ev[i] - base), static_cast<int>(ec[i]));
    }

    return true;
}

static bool saveGraph(const std::string& file, const Graph& g) {
    std::ofstream out(file);
    if (!out) return false;
    if (!g.note.empty()) out << "# " << g.note << "\n";
    out << g.n << " " << g.m() << "\n";
    for (const Edge& e : g.edges)
        out << g.label(e.u) << " " << g.label(e.v) << " " << e.cost << "\n";
    return static_cast<bool>(out);
}

// ==================== RANDOM GRAPH GENERATOR ====================
struct Rng {
    uint32_t x;
    explicit Rng(uint32_t seed) : x(seed ? seed : 2463534242u) {}

    uint32_t next() {
        x ^= x << 13;
        x ^= x >> 17;
        x ^= x << 5;
        return x;
    }

    int range(int a, int b) {
        return a + static_cast<int>(next() % static_cast<uint32_t>(b - a + 1));
    }
};

static void generateGraph(Graph& g, int n, int m, int a, int b, uint32_t seed) {
    Rng rng(seed);
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);

    for (int i = n - 1; i > 0; i--) std::swap(order[i], order[rng.range(0, i)]);

    const bool small = n <= 8192;
    std::vector<bool> mat(small ? static_cast<size_t>(n) * n : 0);
    std::unordered_set<long long> seen;

    auto fresh = [&](int u, int v) {
        long long k = static_cast<long long>(std::min(u, v)) * n + std::max(u, v);
        if (small) {
            if (mat[k]) return false;
            mat[k] = true;
            return true;
        }
        return seen.insert(k).second;
    };

    std::vector<Edge> list;
    list.reserve(m);

    auto take = [&](int u, int v) { list.push_back(Edge{u, v, rng.range(a, b)}); };

    for (int i = 1; i < n; i++) {
        int u = order[rng.range(0, i - 1)], v = order[i];
        fresh(u, v);
        take(u, v);
    }

    while (static_cast<int>(list.size()) < m) {
        int u = rng.range(0, n - 1), v = rng.range(0, n - 1);
        if (u != v && fresh(u, v)) take(u, v);
    }

    for (int i = m - 1; i > 0; i--) std::swap(list[i], list[rng.range(0, i)]);

    g.reset(n, 1);
    for (const Edge& e : list) g.add(e.u, e.v, e.cost);

    std::ostringstream note;
    note << "random graph: n=" << n << ", m=" << m
         << ", costs in [" << a << ", " << b << "], seed=" << seed;
    g.note = note.str();
}

// ==================== OUTPUT & TIMING ====================
static void printGraph(const Graph& g) {
    std::cout << "n=" << g.n << ", m=" << g.m() << ", numbered from " << g.base << "\n";
    if (g.m() > 60) { std::cout << "(a large graph: the edges are not listed)\n"; return; }
    for (const Edge& e : g.edges)
        std::cout << "[" << g.label(e.u) << " " << g.label(e.v) << "] cost " << e.cost << "\n";
}

static void printTree(const Graph& g, const Mst& r, const char* title) {
    std::cout << "\n" << title << "\n";
    if (static_cast<int>(r.edges.size()) <= 60) {
        Cost sum = 0;
        int k = 0;
        for (const Edge& e : r.edges) {
            sum += e.cost;
            std::cout << " " << std::setw(3) << ++k << ". [" << g.label(e.u) << " - "
                      << g.label(e.v) << "] cost " << e.cost
                      << ", running total " << sum << "\n";
        }
    } else {
        std::cout << " (too many edges to list)\n";
    }

    std::cout << "Total cost: " << r.total << " (from "
              << plural(static_cast<long long>(r.edges.size()), "edge", "edges") << ")\n";

    if (r.components > 1)
        std::cout << "The graph is not connected: the result is a forest with "
                  << plural(r.components, "tree", "trees") << ".\n";

    std::cout << "Edges examined: " << r.examined
              << "; updates: " << r.updates << "\n";
}

using Clock = std::chrono::steady_clock;

template <typename F>
static double timeIt(F run, Mst& result, int& runs) {
    double total = 0;
    runs = 0;
    do {
        auto t0 = Clock::now();
        Mst r = run();
        total += std::chrono::duration<double, std::milli>(Clock::now() - t0).count();
        if (!runs) result = r;
        runs++;
    } while (total < 150 && runs < 2000);
    return total / runs;
}

static const char* const ALG_NAME[] = {
    "Prim, array", "Prim, heap",
    "Kruskal, disjoint sets", "Kruskal, labels"
};

static bool tooSlow(int n, int alg) { return n > 50000 && (alg == 0 || alg == 3); }

static Mst runAlg(const Graph& g, int alg, int root) {
    switch (alg) {
        case 0: return primArray(g, root);
        case 1: return primHeap(g, root);
        case 2: return kruskal(g);
        default: return kruskalLabels(g);
    }
}

static void compareAll(const Graph& g) {
    std::cout << "\n" << std::left << std::setw(30) << "Algorithm" << std::right
              << std::setw(12) << "Time (ms)" << std::setw(8) << "Runs"
              << std::setw(12) << "Examined" << std::setw(12) << "Updates"
              << std::setw(18) << "Total cost" << "\n";

    Cost first = 0;
    bool same = true, have = false;

    for (int alg = 0; alg < 4; alg++) {
        if (tooSlow(g.n, alg)) {
            std::cout << std::left << std::setw(30) << ALG_NAME[alg] << std::right
                      << std::setw(12) << "-" << " (skipped: n is too large)\n";
            continue;
        }

        Mst r;
        int runs = 0;
        double ms = timeIt([&]() { return runAlg(g, alg, 0); }, r, runs);

        if (!have) { first = r.total; have = true; }
        else if (r.total != first) same = false;

        std::cout << std::left << std::setw(30) << ALG_NAME[alg]
                  << std::right << std::fixed << std::setprecision(4) << std::setw(12) << ms
                  << std::setw(8) << runs
                  << std::setw(12) << r.examined << std::setw(12) << r.updates
                  << std::setw(18) << r.total << "\n";
    }

    std::cout << (same
        ? "All the variants give the same cost, even if the trees may differ.\n"
        : "ERROR: the costs differ!\n");
}

static void doubling(int n0, int count, int degree, const std::string& csv) {
    std::ofstream out(csv);
    out << "n,m,prim_vector_ms,prim_heap_ms,kruskal_dsu_ms,kruskal_labels_ms\n";
    std::cout << std::right << std::setw(9) << "n" << std::setw(11) << "m";

    const char* const head[] = {"P-array", "P-heap", "K-dsu", "K-labels"};
    for (const char* h : head) std::cout << std::setw(12) << h;
    std::cout << " (ms)\n";

    long long n = n0;
    for (int i = 0; i < count; i++, n *= 2) {
        long long m = degree > 0 ? n * degree : n * (n - 1) / 4;
        m = std::max(m, n - 1);

        if (n > MAX_N || m > MAX_M) {
            std::cout << "Stopped: n or m is over the limit.\n";
            break;
        }

        Graph g;
        generateGraph(g, static_cast<int>(n), static_cast<int>(m), 1, 100000,
                      static_cast<uint32_t>(i + 1));

        std::cout << std::setw(9) << n << std::setw(11) << m;
        out << n << "," << m;

        Cost first = 0;
        bool have = false;

        for (int alg = 0; alg < 4; alg++) {
            if (tooSlow(g.n, alg)) {
                std::cout << std::setw(12) << "-";
                out << ",";
                continue;
            }

            Mst r;
            int runs = 0;
            double ms = timeIt([&]() { return runAlg(g, alg, 0); }, r, runs);

            if (!have) { first = r.total; have = true; }
            else if (r.total != first) std::cout << " ERROR";

            std::cout << std::fixed << std::setprecision(3) << std::setw(12) << ms << std::flush;
            out << "," << ms;
        }
        std::cout << "\n";
        out << "\n";
    }

    std::cout << "The results are in " << csv << ".\n";
}

// ==================== INTERACTIVE MENU & MAIN ====================
enum Ask { OK, BAD, END };

static Ask askLine(const std::string& prompt, std::string& line) {
    std::cout << prompt;
    if (!std::getline(std::cin, line)) return END;
    size_t a = line.find_first_not_of(" \t\r"), b = line.find_last_not_of(" \t\r");
    line = (a == std::string::npos) ? "" : line.substr(a, b - a + 1);
    return OK;
}

static Ask askNum(const std::string& prompt, long long lo, long long hi, long long& x,
                  const long long* dflt = nullptr) {
    std::string line;
    if (askLine(prompt, line) == END) return END;
    if (line.empty() && dflt) { x = *dflt; return OK; }

    std::vector<long long> v;
    if (!parseNums(line, v) || v.size() != 1 || v[0] < lo || v[0] > hi) {
        std::cout << "Invalid value: enter a whole number between "
                  << lo << " and " << hi << ".\n";
        return BAD;
    }
    x = v[0];
    return OK;
}

static Ask optLoadSave(Graph& g, bool load) {
    std::string file, err;
    if (askLine("File name: ", file) == END) return END;
    if (file.empty()) { std::cout << "Empty name.\n"; return BAD; }

    if (!load) {
        std::cout << (saveGraph(file, g)
            ? "Graph saved to " + file + ".\n"
            : std::string("The file cannot be written.\n"));
        return OK;
    }

    Graph h;
    if (!loadGraph(file, h, err)) {
        std::cout << file << ": " << err << ".\n";
        return BAD;
    }
    g = h;
    std::cout << "Graph loaded.\n";
    printGraph(g);
    return OK;
}

static Ask optGenerate(Graph& g) {
    long long n = 0, m = 0, a = 0, b = 0, seed = 0, one = 1;
    Ask r = askNum("Number of vertices n: ", 1, MAX_N, n);
    if (r == OK) r = askNum("Number of edges m: ", 0, MAX_M, m);
    if (r == OK) r = askNum("Minimum cost a: ", -1000000, 1000000, a);
    if (r == OK) r = askNum("Maximum cost b: ", -1000000, 1000000, b);
    if (r == OK) r = askNum("Seed (Enter = 1): ", 0, UINT32_MAX, seed, &one);
    if (r != OK) return r;

    long long most = n * (n - 1) / 2;
    if (m < n - 1 || m > most) {
        std::cout << "For a connected graph, m must be between "
                  << n - 1 << " and " << most << ".\n";
        return BAD;
    }
    if (a > b) { std::cout << "a must not exceed b.\n"; return BAD; }

    generateGraph(g, static_cast<int>(n), static_cast<int>(m), static_cast<int>(a),
                  static_cast<int>(b), static_cast<uint32_t>(seed));
    std::cout << "Graph generated.\n";
    printGraph(g);
    return OK;
}

static Ask optRun(const Graph& g, int alg) {
    long long root = g.base;
    if (alg < 2) {
        long long dflt = g.base;
        Ask a = askNum("Root (Enter = " + std::to_string(g.base) + "): ",
                       g.base, g.base + g.n - 1, root, &dflt);
        if (a != OK) return a;
    }

    auto t0 = Clock::now();
    Mst r = runAlg(g, alg, static_cast<int>(root - g.base));
    double ms = std::chrono::duration<double, std::milli>(Clock::now() - t0).count();

    printTree(g, r, ALG_NAME[alg]);
    std::cout << "Time: " << std::fixed << std::setprecision(3) << ms << " ms\n";
    return OK;
}

static Ask optDoubling() {
    long long n0 = 0, cnt = 0, deg = 0, d5 = 5;
    Ask r = askNum("Starting n: ", 2, MAX_N, n0);
    if (r == OK) r = askNum("How many graphs: ", 1, 12, cnt);
    if (r == OK) r = askNum("The degree m/n (0 = dense graph, Enter = 5): ", 0, 1000, deg, &d5);
    if (r != OK) return r;

    doubling(static_cast<int>(n0), static_cast<int>(cnt), static_cast<int>(deg), "dublare_apm.csv");
    return OK;
}

static const char MENU[] =
    "\n---- Minimum spanning trees ----\n"
    " 1. Load a graph from a file\n"
    " 2. Generate a random graph\n"
    " 3. Save the graph to a file\n"
    " 4. Show the graph\n"
    " 5. Prim with an array\n"
    " 6. Prim with a min-heap\n"
    " 7. Kruskal with disjoint sets\n"
    " 8. Kruskal with labels\n"
    " 9. Compare the times on the current graph\n"
    "10. The doubling experiment\n"
    " 0. Exit\n";

int main(int argc, char** argv) {
    Graph g;
    generateGraph(g, 6, 10, 1, 9, 1);

    if (argc > 1) {
        std::string err;
        Graph h;
        if (loadGraph(argv[1], h, err)) {
            g = h;
            std::cout << "Loaded " << argv[1] << ".\n";
        } else {
            std::cout << argv[1] << ": " << err << ".\n";
            return 1;
        }
    } else {
        std::cout << "The initial graph is random (n=6, m=10).\n";
    }

    printGraph(g);

    for (;;) {
        std::cout << MENU;
        long long opt = 0;
        Ask a = askNum("Option: ", 0, 10, opt);
        if (a == END || (a == OK && opt == 0)) break;
        if (a == BAD) continue;

        if (opt == 1) a = optLoadSave(g, true);
        else if (opt == 2) a = optGenerate(g);
        else if (opt == 3) a = optLoadSave(g, false);
        else if (opt == 4) printGraph(g);
        else if (opt >= 5 && opt <= 8) a = optRun(g, static_cast<int>(opt) - 5);
        else if (opt == 9) compareAll(g);
        else a = optDoubling();

        if (a == END) break;
    }

    return 0;
}