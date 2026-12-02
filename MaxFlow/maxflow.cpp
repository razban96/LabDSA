/*
   maxflow.cpp

   Flux maxim / Maximum flow
   Edmonds-Karp (Ford-Fulkerson cu BFS) pas cu pas, plus comparatie cu:
     - Greedy fara muchii inverse (gresit in general)
     - Ford-Fulkerson cu DFS
     - Ford-Fulkerson cu alegerea cea mai nefavorabila a drumului (doar n<=12)

   Graful se poate citi din fisier, de la tastatura, se poate genera aleator
   sau se poate alege un exemplu inclus. Formatul de fisier (acelasi ca in platforma web):
     # comentariu (pana la sfarsitul liniei)
     n m s t (noduri, muchii, sursa, destinatia; noduri numerotate 0..n-1)
     u v c (de m ori: muchie u -> v cu capacitatea c>0)
     names N0 ... Nn-1 (optional: nume pentru noduri)

   Compilare / Build: g++ -std=c++17 -O2 -Wall -o maxflow maxflow.cpp
   Rulare / Run:     ./maxflow                  # meniu interactiv
                     ./maxflow graf_exemplu.txt # incarca fisierul, apoi meniul
                     ./maxflow --en             # mesaje in engleza
*/

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <queue>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

/* Limba mesajelor / message language */
static bool EN = false;
static const char *T(const char *ro, const char *en) { return EN ? en : ro; }

/* Graful: matricea capacitatilor cap[u][v] (muchiile multiple se aduna) */
struct Graph {
    int n = 0, s = 0, t = 0;
    vector<vector<int>> cap;
    vector<string> name;

    int edgeCount() const {
        int m = 0;
        for (int u = 0; u < n; ++u)
            for (int v = 0; v < n; ++v)
                m += cap[u][v] > 0;
        return m;
    }
};

static const int MAXN = 1000;

static void initGraph(Graph &g, int n, int s, int t) {
    g.n = n; g.s = s; g.t = t;
    g.cap.assign(n, vector<int>(n, 0));
    g.name.resize(n);
    for (int i = 0; i < n; ++i) g.name[i] = to_string(i);
}

/* Cititor de cuvinte care sare peste comentariile '#' / token reader skipping comments */
static bool nextToken(istream &in, string &tok) {
    tok.clear();
    char ch;
    while (in.get(ch)) {
        if (ch == '#') {
            // comentariu pana la capatul liniei
            if (!tok.empty()) { in.unget(); return true; }
            string rest; getline(in, rest);
            continue;
        }
        if (isspace(static_cast<unsigned char>(ch))) {
            if (!tok.empty()) { in.unget(); return true; } // lasam '\n' in flux / keep the newline
            continue;
        }
        tok += ch;
    }
    return !tok.empty();
}

static bool nextInt(istream &in, long long &x) {
    string tok;
    if (!nextToken(in, tok)) return false;
    try {
        size_t pos = 0;
        x = stoll(tok, &pos);
        return pos == tok.size();
    } catch (...) { return false; }
}

/* Citeste un graf in formatul de mai sus. prompt = true la citirea de la tastatura. */
static bool readGraph(istream &in, Graph &g, string &err, bool prompt) {
    long long n, m, s, t;
    if (prompt) cout << T("n m s t (noduri, muchii, sursa, destinatia; noduri 0..n-1): ",
                             "n m s t (nodes, edges, source, sink; nodes 0..n-1): ");
    if (!nextInt(in, n) || !nextInt(in, m) || !nextInt(in, s) || !nextInt(in, t)) {
        err = T("antetul trebuie sa fie: n m s t", "the header must be: n m s t"); return false;
    }
    if (n < 2 || n > MAXN) { err = T("n trebuie sa fie intre 2 si 1000", "n must be between 2 and 1000"); return false; }
    if (m < 0 || m > n * (n - 1) * 4) { err = T("numar de muchii invalid", "invalid number of edges"); return false; }
    if (s < 0 || s >= n || t < 0 || t >= n || s == t) {
        err = T("s si t trebuie sa fie noduri diferite din 0..n-1", "s and t must be different nodes in 0..n-1"); return false;
    }

    Graph h;
    initGraph(h, (int)n, (int)s, (int)t);

    for (long long i = 0; i < m; ++i) {
        long long u, v, c;
        if (prompt) cout << T("muchia ", "edge ") << i + 1 << "/" << m << " (u v c): ";
        if (!nextInt(in, u) || !nextInt(in, v) || !nextInt(in, c)) {
            err = string(T("muchia ", "edge ")) + to_string(i + 1) + T(": se asteapta trei numere u v c", ": expected three numbers u v c");
            return false;
        }
        if (u < 0 || u >= n || v < 0 || v >= n || u == v) {
            err = string(T("muchia ", "edge ")) + to_string(i + 1) + T(": noduri invalide", ": invalid nodes"); return false;
        }
        if (c <= 0 || c > 1000000000LL) {
            err = string(T("muchia ", "edge ")) + to_string(i + 1) + T(": capacitatea trebuie sa fie > 0", ": capacity must be > 0");
            return false;
        }
        long long sum = (long long)h.cap[u][v] + c;
        h.cap[u][v] = (int)min<long long>(sum, INT_MAX / 4);
    }

    // optional: names N0 ... Nn-1
    if (!prompt) {
        string tok;
        if (nextToken(in, tok) && (tok == "names" || tok == "nume")) {
            for (int i = 0; i < h.n; ++i)
                if (!nextToken(in, h.name[i])) { err = T("linia 'names' are prea putine nume", "the 'names' line has too few names"); return false; }
        }
    }
    g = h;
    return true;
}

static bool saveGraph(const Graph &g, const string &file) {
    ofstream out(file);
    if (!out) return false;
    out << "# " << T("Graf salvat de maxflow.cpp", "Graph saved by maxflow.cpp") << "\n";
    out << "# n m s t\n" << g.n << " " << g.edgeCount() << " " << g.s << " " << g.t << "\n";
    out << "# u v c\n";
    for (int u = 0; u < g.n; ++u)
        for (int v = 0; v < g.n; ++v)
            if (g.cap[u][v] > 0) out << u << " " << v << " " << g.cap[u][v] << "\n";
    out << "names";
    for (auto &x : g.name) out << " " << x;
    out << "\n";
    return true;
}

/* Generator aleator (xorshift32; aceeasi secventa ca in platforma web) */
struct XorShift32 {
    uint32_t x;
    explicit XorShift32(uint32_t seed) : x(seed ? seed : 2463534242u) {}
    uint32_t next() { x ^= x << 13; x ^= x >> 17; x ^= x << 5; return x; }
};

/* n noduri, s=0, t=n-1; drum garantat s->k->t; apoi fiecare pereche (u,v)
   primeste o muchie cu probabilitatea p%, capacitate 1..cmax (fara muchii antiparalele). */
static void generateGraph(Graph &g, int n, int p, int cmax, uint32_t seed) {
    XorShift32 rng(seed);
    initGraph(g, n, 0, n - 1);
    if (n > 2) {
        int k = 1 + (int)(rng.next() % (uint32_t)(n - 2));
        g.cap[0][k] = 1 + (int)(rng.next() % (uint32_t)cmax);
        g.cap[k][n - 1] = 1 + (int)(rng.next() % (uint32_t)cmax);
    } else {
        g.cap[0][1] = 1 + (int)(rng.next() % (uint32_t)cmax);
    }
    for (int u = 0; u < n; ++u)
        for (int v = 0; v < n; ++v) {
            if (u == v || v == g.s || u == g.t) continue;
            if (g.cap[u][v] > 0 || g.cap[v][u] > 0) continue;
            if ((int)(rng.next() % 100u) < p)
                g.cap[u][v] = 1 + (int)(rng.next() % (uint32_t)cmax);
        }
}

/* Exemple incluse / built-in examples */
struct Example { const char *ro, *en; int n, s, t; vector<string> names; vector<array<int, 3>> edges; };

static const vector<Example> &examples() {
    static const vector<Example> ex = {
        {"Exemplul minimal (de ce muchii inverse), flux maxim 20",
         "Minimal example (why backward edges), max flow 20", 4, 0, 3, {"S", "A", "B", "T"},
         {{0, 1, 10}, {0, 2, 10}, {1, 2, 10}, {1, 3, 10}, {2, 3, 10}}},

        {"EK foloseste o muchie inversa, flux maxim 7",
         "EK uses a backward edge, max flow 7", 6, 0, 5, {"S", "A", "B", "C", "D", "T"},
         {{0, 1, 5}, {0, 4, 3}, {1, 2, 4}, {1, 3, 3}, {2, 5, 4}, {3, 5, 3}, {4, 2, 3}}},

        {"Exemplul clasic CLRS / GfG, flux maxim 23",
         "Classic CLRS / GfG example, max flow 23", 6, 0, 5, {"s", "v1", "v2", "v3", "v4", "t"},
         {{0, 1, 16}, {0, 2, 13}, {1, 2, 10}, {2, 1, 4}, {1, 3, 12}, {3, 2, 9}, {2, 4, 14}, {4, 3, 7}, {3, 5, 20}, {4, 5, 4}}},

        {"Cazul nefavorabil pentru Ford-Fulkerson, flux maxim 2000",
         "Worst case for Ford-Fulkerson, max flow 2000", 4, 0, 3, {"S", "A", "B", "T"},
         {{0, 1, 1000}, {0, 2, 1000}, {1, 2, 1}, {1, 3, 1000}, {2, 3, 1000}}},
    };
    return ex;
}

static void loadExample(Graph &g, const Example &e) {
    initGraph(g, e.n, e.s, e.t);
    g.name = e.names;
    for (const auto &x : e.edges) g.cap[x[0]][x[1]] += x[2];
}

/* Algoritmii. Tinem fluxul F pe muchiile originale; capacitatea
   reziduala este r(u,v) = c(u,v) - f(u,v) + f(v,u).
   Termenul f(v,u) este muchia inversa: flux care poate fi anulat. */
enum Algo { GREEDY, FF_DFS, FF_WORST, EDMONDS_KARP };

static const char *algoName(Algo a) {
    switch (a) {
        case GREEDY:      return T("Greedy (fara muchii inverse)", "Greedy (no backward edges)");
        case FF_DFS:      return T("Ford-Fulkerson (DFS)", "Ford-Fulkerson (DFS)");
        case FF_WORST:    return T("Ford-Fulkerson (drum nefavorabil)", "Ford-Fulkerson (worst path)");
        default:          return T("Edmonds-Karp (BFS)", "Edmonds-Karp (BFS)");
    }
}

struct Flow {
    const Graph &g;
    bool back; // false = greedy: nu exista muchii inverse
    vector<vector<int>> F;

    Flow(const Graph &g_, bool back_) : g(g_), back(back_), F(g_.n, vector<int>(g_.n, 0)) {}

    int r(int u, int v) const { return g.cap[u][v] - F[u][v] + (back ? F[v][u] : 0); }

    /* BFS: cel mai scurt drum (numar de muchii); reach = noduri accesibile din s */
    vector<int> bfsPath(vector<char> &reach) const {
        int n = g.n;
        vector<int> parent(n, -1);
        reach.assign(n, 0);
        queue<int> q; q.push(g.s); reach[g.s] = 1;
        while (!q.empty() && !reach[g.t]) {
            int u = q.front(); q.pop();
            for (int v = 0; v < n; ++v)
                if (!reach[v] && r(u, v) > 0) { reach[v] = 1; parent[v] = u; q.push(v); }
        }
        return buildPath(parent, reach);
    }

    /* DFS iterativ, vecinii in ordinea indicilor */
    vector<int> dfsPath(vector<char> &reach) const {
        int n = g.n;
        vector<int> parent(n, -1), next(n, 0), st;
        reach.assign(n, 0);
        st.push_back(g.s); reach[g.s] = 1;
        while (!st.empty() && !reach[g.t]) {
            int u = st.back();
            int &v = next[u];
            while (v < n && (reach[v] || r(u, v) <= 0)) ++v;
            if (v == n) { st.pop_back(); continue; }
            reach[v] = 1; parent[v] = u; st.push_back(v);
        }
        return buildPath(parent, reach);
    }

    /* Cel mai nefavorabil drum: bottleneck minim (la egalitate, cel mai lung). Exponential: n<=12. */
    vector<int> worstPath(vector<char> &reach) const {
        vector<int> best, cur{g.s};
        vector<char> on(g.n, 0); on[g.s] = 1;
        int bestB = INT_MAX;
        long long count = 0;
        enumerate(g.s, INT_MAX, cur, on, best, bestB, count);
        vector<int> dummy = dfsPath(reach); // calculeaza reach pentru taietura
        if (best.empty()) return dummy;
        return best;
    }

    void enumerate(int u, int bn, vector<int> &cur, vector<char> &on, vector<int> &best, int &bestB, long long &count) const {
        if (count > 200000) return;
        if (u == g.t) {
            ++count;
            if (bn < bestB || (bn == bestB && cur.size() > best.size())) { bestB = bn; best = cur; }
            return;
        }
        for (int v = 0; v < g.n; ++v) {
            int rv = r(u, v);
            if (!on[v] && rv > 0) {
                on[v] = 1; cur.push_back(v);
                enumerate(v, min(bn, rv), cur, on, best, bestB, count);
                cur.pop_back(); on[v] = 0;
            }
        }
    }

    vector<int> buildPath(const vector<int> &parent, const vector<char> &reach) const {
        vector<int> p;
        if (!reach[g.t]) return p;
        for (int v = g.t; v != -1; v = parent[v]) p.push_back(v);
        reverse(p.begin(), p.end());
        return p;
    }

    /* Augmentare: pe fiecare muchie intai anulam flux de pe muchia opusa (muchia inversa),
       restul il adaugam inainte. Intoarce delta (bottleneck). */
    int augment(const vector<int> &p, ostream *log) {
        int delta = INT_MAX;
        for (size_t i = 0; i + 1 < p.size(); ++i) delta = min(delta, r(p[i], p[i + 1]));

        if (log) {
            *log << "  ";
            for (size_t i = 0; i + 1 < p.size(); ++i)
                *log << "r(" << g.name[p[i]] << "," << g.name[p[i + 1]] << ")=" << r(p[i], p[i + 1]) << " ";
            *log << "=> delta = " << delta << "\n";
        }

        for (size_t i = 0; i + 1 < p.size(); ++i) {
            int u = p[i], v = p[i + 1];
            int x = back ? min(delta, F[v][u]) : 0;
            if (x > 0) {
                F[v][u] -= x;
                if (log) *log << "  " << g.name[u] << " ~> " << g.name[v]
                             << T(" este muchie inversa: anuleaza ", " is a backward edge: cancels ")
                             << x << T(" unitati de pe ", " units on ") << g.name[v] << " -> " << g.name[u] << "\n";
            }
            F[u][v] += delta - x;
        }
        return delta;
    }
};

static string pathText(const Graph &g, const Flow &fl, const vector<int> &p) {
    string s = g.name[p[0]];
    for (size_t i = 0; i + 1 < p.size(); ++i) {
        bool isBack = fl.back && fl.F[p[i + 1]][p[i]] > 0;
        s += isBack ? " ~> " : " -> ";
        s += g.name[p[i + 1]];
    }
    return s;
}

struct Result { long long flow = 0; long long aug = 0; bool stopped = false; double ms = 0; };

static Result maxFlow(const Graph &g, Algo a, bool verbose, long long maxAug = 5000000) {
    auto t0 = chrono::steady_clock::now();
    Flow fl(g, a != GREEDY);
    Result res;
    vector<char> reach;

    while (true) {
        vector<int> p = a == EDMONDS_KARP ? fl.bfsPath(reach)
                      : a == FF_WORST    ? fl.worstPath(reach)
                                         : fl.dfsPath(reach);
        if (p.empty()) break;
        if (res.aug >= maxAug) { res.stopped = true; break; }
        ++res.aug;
        if (verbose) {
            cout << T("Iteratia ", "Iteration ") << res.aug << ": " << pathText(g, fl, p)
                 << " (" << p.size() - 1 << T(" muchii)", " edges)") << "\n";
        }
        res.flow += fl.augment(p, verbose ? &cout : nullptr);
        if (verbose) cout << T("  flux total = ", "  total flow = ") << res.flow << "\n";
    }

    res.ms = chrono::duration<double, milli>(chrono::steady_clock::now() - t0).count();

    if (verbose) {
        cout << "\n" << T("Nu mai exista drum de ameliorare de la ", "No augmenting path left from ")
             << g.name[g.s] << T(" la ", " to ") << g.name[g.t] << ".\n";
        cout << T("Fluxul pe muchii (f/c):\n", "Flow on edges (f/c):\n");
        for (int u = 0; u < g.n; ++u)
            for (int v = 0; v < g.n; ++v)
                if (g.cap[u][v] > 0)
                    cout << "  " << setw(4) << g.name[u] << " -> " << left << setw(4) << g.name[v] << right
                         << setw(8) << fl.F[u][v] << " / " << g.cap[u][v] << "\n";

        if (a != GREEDY) {
            long long cut = 0;
            cout << T("Taietura minima: S = { ", "Minimum cut: S = { ");
            for (int v = 0; v < g.n; ++v) if (reach[v]) cout << g.name[v] << " ";
            cout << "}\n";
            for (int u = 0; u < g.n; ++u)
                for (int v = 0; v < g.n; ++v)
                    if (reach[u] && !reach[v] && g.cap[u][v] > 0) {
                        cout << "  " << g.name[u] << " -> " << g.name[v] << " c = " << g.cap[u][v] << "\n";
                        cut += g.cap[u][v];
                    }
            cout << T("Capacitatea taieturii = ", "Cut capacity = ") << cut
                 << (cut == res.flow ? T(" = flux maxim (flux maxim taietura minima)", " = max flow (max-flow min-cut)") : "") << "\n";
            cout << T("FLUX MAXIM = ", "MAXIMUM FLOW = ") << res.flow << " (" << res.aug << T(" augmentari)\n", " augmentations)\n");
        }
    }
    return res;
}

/* Interfata / user interface */

static bool readLine(string &line) {
    if (!getline(cin, line)) return false;
    while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
    return true;
}

static bool askInt(const string &q, long long lo, long long hi, long long def, long long &out) {
    while (true) {
        cout << q << " [" << def << "]: ";
        string line;
        if (!readLine(line)) return false;
        if (line.empty()) { out = def; return true; }
        try {
            size_t pos = 0;
            long long x = stoll(line, &pos);
            if (pos == line.size() && x >= lo && x <= hi) { out = x; return true; }
        } catch (...) {}
        cout << T("Valoare invalida, interval ", "Invalid value, range ") << lo << ".." << hi << ".\n";
    }
}

static void printGraph(const Graph &g) {
    cout << "n = " << g.n << ", m = " << g.edgeCount() << ", s = " << g.name[g.s] << ", t = " << g.name[g.t] << "\n";
    if (g.edgeCount() > 60) {
        cout << T("(graf mare: afisez doar primele 60 de muchii)\n", "(large graph: showing the first 60 edges)\n");
    }
    int shown = 0;
    for (int u = 0; u < g.n && shown < 60; ++u)
        for (int v = 0; v < g.n && shown < 60; ++v)
            if (g.cap[u][v] > 0) {
                cout << "  " << setw(4) << g.name[u] << " -> " << left << setw(4) << g.name[v] << right
                     << " c = " << g.cap[u][v] << "\n";
                ++shown;
            }
}

static void compare(const Graph &g) {
    cout << "\n" << left << setw(36) << T("Algoritm", "Algorithm") << right << setw(12) << T("Flux", "Flow")
         << setw(14) << T("Augmentari", "Augment.") << setw(12) << "ms" << "\n";

    long long best = maxFlow(g, EDMONDS_KARP, false).flow;

    for (Algo a : {GREEDY, FF_DFS, FF_WORST, EDMONDS_KARP}) {
        if (a == FF_WORST && g.n > 12) {
            cout << left << setw(36) << algoName(a) << right << setw(38) << T("omis (n > 12)", "skipped (n > 12)") << "\n";
            continue;
        }

        Result r = maxFlow(g, a, false);
        cout << left << setw(36) << algoName(a) << right << setw(12) << r.flow << setw(14) << r.aug
             << setw(12) << fixed << setprecision(2) << r.ms;

        if (r.stopped) cout << T(" oprit (prea multe iteratii)", " stopped (too many iterations)");
        else if (r.flow != best) cout << T(" <- gresit, maximul este ", " <- wrong, the maximum is ") << best;
        cout << "\n";
    }
}

static bool hasGraph(const Graph &g) {
    if (g.n == 0) cout << T("Incarcati intai un graf (optiunile 1-4).\n", "Load a graph first (options 1-4).\n");
    return g.n > 0;
}

int main(int argc, char **argv) {
    Graph g;
    string startFile;
    bool langGiven = false;

    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a == "--en") { EN = true; langGiven = true; }
        else if (a == "ro") { EN = false; langGiven = true; }
        else startFile = a;
    }

    if (!langGiven) {
        cout << "Limba / Language: 1 Romana, 2 English: ";
        string line;
        if (!readLine(line)) return 0;
        EN = (line == "2");
    }

    if (!startFile.empty()) {
        ifstream in(startFile);
        string err;
        if (!in) cout << T("Nu pot deschide ", "Cannot open ") << startFile << "\n";
        else if (!readGraph(in, g, err, false)) cout << T("Eroare: ", "Error: ") << err << "\n";
        else {
            cout << T("Graf incarcat din ", "Graph loaded from ") << startFile << ": ";
            printGraph(g);
        }
    }

    while (true) {
        cout << "\n=== " << T("FLUX MAXIM", "MAXIMUM FLOW") << " ===\n"
             << T(" 1. Citire graf din fisier\n", " 1. Read graph from file\n")
             << T(" 2. Citire graf de la tastatura\n", " 2. Read graph from keyboard\n")
             << T(" 3. Generare graf aleator\n", " 3. Generate a random graph\n")
             << T(" 4. Exemple incluse\n", " 4. Built-in examples\n")
             << T(" 5. Afisare graf\n", " 5. Show graph\n")
             << T(" 6. Edmonds-Karp pas cu pas\n", " 6. Edmonds-Karp step by step\n")
             << T(" 7. Comparatie algoritmi\n", " 7. Compare algorithms\n")
             << T(" 8. Salvare graf in fisier\n", " 8. Save graph to file\n")
             << T(" 0. Iesire\n", " 0. Exit\n")
             << T("Optiune: ", "Option: ");

        string line;
        if (!readLine(line)) break;
        if (line == "0") break;

        if (line == "1") {
            cout << T("Fisier", "File") << " [graf_exemplu.txt]: ";
            string file;
            if (!readLine(file)) break;
            if (file.empty()) file = "graf_exemplu.txt";
            ifstream in(file);
            string err;
            if (!in) { cout << T("Nu pot deschide ", "Cannot open ") << file << "\n"; continue; }
            if (!readGraph(in, g, err, false)) { cout << T("Eroare: ", "Error: ") << err << "\n"; continue; }
            cout << T("Graf incarcat: ", "Graph loaded: "); printGraph(g);
        } else if (line == "2") {
            string err;
            Graph h;
            cout << T("Formatul: n m s t, apoi m linii u v c (noduri 0..n-1).\n",
                     "Format: n m s t, then m lines u v c (nodes 0..n-1).\n");
            if (!readGraph(cin, h, err, true)) {
                cout << T("Eroare: ", "Error: ") << err << "\n";
                cin.clear();
            } else {
                g = h;
                cout << T("Graf citit: ", "Graph read: "); printGraph(g);
            }
            cin.ignore(numeric_limits<streamsize>::max(), '\n');
        } else if (line == "3") {
            long long n, p, cmax, seed;
            if (!askInt(T("Numar de noduri n", "Number of nodes n"), 2, MAXN, 8, n)) break;
            if (!askInt(T("Densitate p (% din perechi)", "Density p (% of pairs)"), 0, 100, 30, p)) break;
            if (!askInt(T("Capacitate maxima", "Maximum capacity"), 1, 1000000, 20, cmax)) break;
            if (!askInt(T("Seed (acelasi seed = acelasi graf, si in platforma web)", "Seed (same seed = same graph, also in the web lab)"), 0, 4294967295LL, 42, seed)) break;
            generateGraph(g, (int)n, (int)p, (int)cmax, (uint32_t)seed);
            cout << T("Graf generat: ", "Generated graph: "); printGraph(g);
        } else if (line == "4") {
            const auto &ex = examples();
            for (size_t i = 0; i < ex.size(); ++i)
                cout << " " << i + 1 << ". " << (EN ? ex[i].en : ex[i].ro) << "\n";
            long long k;
            if (!askInt(T("Exemplul", "Example"), 1, (long long)ex.size(), 1, k)) break;
            loadExample(g, ex[k - 1]);
            cout << T("Graf incarcat: ", "Graph loaded: "); printGraph(g);
        } else if (line == "5") {
            if (hasGraph(g)) printGraph(g);
        } else if (line == "6") {
            if (!hasGraph(g)) continue;
            if (g.n > 50) cout << T("Graf mare: pasii pot fi multi.\n", "Large graph: there may be many steps.\n");
            maxFlow(g, EDMONDS_KARP, true);
        } else if (line == "7") {
            if (hasGraph(g)) compare(g);
        } else if (line == "8") {
            if (!hasGraph(g)) continue;
            cout << T("Fisier", "File") << " [graf_salvat.txt]: ";
            string file;
            if (!readLine(file)) break;
            if (file.empty()) file = "graf_salvat.txt";
            cout << (saveGraph(g, file) ? T("Salvat in ", "Saved to ") : T("Nu pot scrie ", "Cannot write ")) << file << "\n";
        } else {
            cout << T("Optiune necunoscuta.\n", "Unknown option.\n");
        }
    }
    return 0;
}