// kmp.cpp
//
// Searching for a pattern in a text: brute force, the Knuth-Morris-Pratt
// algorithm (with the prefix function) and the deterministic finite automaton
// built from the pattern.
//
// Starts from the implementation in the ADS git (SubstringSearch/KMP by
// Constantinescu Adrian) and rewrites it in standard C++, with no
// operating-system-specific libraries.
//
// The text and the pattern are read from the keyboard or from a file (see
// options 1-3). Positions are counted from 0, as in C; the program works on
// bytes.
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -o kmp kmp.cpp
// Run:     ./kmp data/Input.in
//          ./kmp

#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

// ==================== the algorithms ====================

// Brute force: the pattern is placed at every shift s in turn and compared
// character by character.
vector<int> bruteForce(const string &T, const string &P,
                       long long &comparisons) {
  vector<int> found;
  int n = (int)T.size(), m = (int)P.size();
  if (m == 0 || m > n)
    return found;
  for (int s = 0; s + m <= n; s++) {
    int j = 0;
    while (j < m) {
      comparisons++;
      if (T[(size_t)(s + j)] != P[(size_t)j])
        break; // mismatch: next shift
      j++;
    }
    if (j == m)
      found.push_back(s); // all m characters match
  }
  return found;
}

// Prefix function: pi[q] = length of the longest proper border of the prefix
// P[0..q]. A border is a string that is both a prefix and a suffix; proper =
// shorter than the string.
vector<int> prefixFunction(const string &P, long long &comparisons) {
  int m = (int)P.size();
  vector<int> pi((size_t)m, 0); // pi[0] = 0: one character has no proper border
  int k = 0;
  for (int q = 1; q < m; q++) {
    while (true) {
      comparisons++;
      if (P[(size_t)k] == P[(size_t)q]) {
        k++;
        break;
      } // the border is extended by P[q]
      if (k == 0)
        break;               // no border can be extended any more
      k = pi[(size_t)k - 1]; // try the next, shorter border
    }
    pi[(size_t)q] = k;
  }
  return pi;
}

// KMP search: the text is scanned once; k = how many characters of the pattern
// match.
vector<int> kmpSearch(const string &T, const string &P, const vector<int> &pi,
                      long long &comparisons) {
  vector<int> found;
  int n = (int)T.size(), m = (int)P.size();
  if (m == 0 || m > n)
    return found;

  int k = 0;
  for (int i = 0; i < n; i++) {
    while (true) {
      comparisons++;
      if (P[(size_t)k] == T[(size_t)i]) {
        k++;
        break;
      } // match: one more character of the pattern
      if (k == 0)
        break;               // mismatch on the first character: move on to T[i+1]
      k = pi[(size_t)k - 1]; // mismatch: the pattern slides to the border pi[k-1]
    }
    if (k == m) { // the whole pattern matches
      found.push_back(i - m + 1);
      k = pi[(size_t)m - 1]; // continue with the longest border of the pattern
    }
  }
  return found;
}

// The deterministic finite automaton (Sedgewick and Wayne, section 5.3): state
// j = how many characters of the pattern match. The alphabet is compressed:
// letter 0 means "any character that does not occur in the pattern", and
// letters 1..R-1 are the distinct characters of the pattern.
struct DFA {
  int m = 0, R = 1;   // states 0..m, R letters
  int code[256] = {}; // code[c] = letter of character c (0 = does not occur)
  string letters;     // letters[r] = character of letter r (r >= 1)
  vector<int> next;   // next[r * (m + 1) + j] = next state

  int go(int r, int j) const {
    return next[(size_t)r * (size_t)(m + 1) + (size_t)j];
  }
};

DFA buildDFA(const string &P, long long &cells) {
  DFA A;
  A.m = (int)P.size();
  for (int c = 0; c < 256; c++)
    A.code[c] = 0;
  A.letters = string(1, '\0');

  if (P.empty()) {
    A.next.assign(1, 0);
    return A;
  }

  for (size_t j = 0; j < P.size(); j++) {
    unsigned char c = (unsigned char)P[j];
    if (A.code[c] == 0) {
      A.code[c] = (int)A.letters.size();
      A.letters += (char)c;
    }
  }
  A.R = (int)A.letters.size();

  int M = A.m, W = M + 1;
  A.next.assign((size_t)A.R * (size_t)W, 0);
  A.next[(size_t)A.code[(unsigned char)P[0]] * (size_t)W + 0] =
      1; // from state 0 only P[0] advances

  int X = 0; // the restart state
  for (int j = 1; j <= M; j++) {
    for (int r = 0; r < A.R; r++)
      A.next[(size_t)r * (size_t)W + (size_t)j] =
          A.next[(size_t)r * (size_t)W + (size_t)X]; // mismatch: as from state X
    cells += A.R;
    if (j < M) {
      int r = A.code[(unsigned char)P[(size_t)j]];
      A.next[(size_t)r * (size_t)W + (size_t)j] = j + 1; // match: state j+1
      X = A.next[(size_t)r * (size_t)W +
                 (size_t)X]; // X = state of the automaton after P[1..j]
    }
  }
  return A;
}

vector<int> dfaSearch(const string &T, const DFA &A, long long &transitions) {
  vector<int> found;
  if (A.m == 0 || A.m > (int)T.size())
    return found;
  int j = 0, W = A.m + 1;
  for (size_t i = 0; i < T.size(); i++) {
    j = A.next[(size_t)A.code[(unsigned char)T[i]] * (size_t)W +
               (size_t)j]; // a single transition per character
    transitions++;
    if (j == A.m)
      found.push_back((int)i - A.m + 1);
  }
  return found;
}

// ==================== input and output ====================

struct Data {
  string text, pattern, source;
};

bool endOfInput = false;

bool readLine(string &s) {
  if (!getline(cin, s)) {
    endOfInput = true;
    return false;
  }
  if (!s.empty() && s[s.size() - 1] == '\r')
    s.erase(s.size() - 1);
  return true;
}

// Reads an integer in [lo, hi]; a bare Enter means the default value.
long long readNumber(const string &prompt, long long lo, long long hi,
                     long long def) {
  while (true) {
    cout << prompt << " [" << def << "]: ";
    string s;
    if (!readLine(s))
      return def;
    size_t a = s.find_first_not_of(" \t");
    if (a == string::npos)
      return def;
    char *end = nullptr;
    long long v = strtoll(s.c_str() + a, &end, 10);
    while (*end == ' ' || *end == '\t')
      end++;
    if (end != s.c_str() + a && *end == '\0' && v >= lo && v <= hi)
      return v;
    cout << " Invalid value: expected an integer between " << lo << " and "
         << hi << ".\n";
  }
}

bool askYes(const string &prompt, bool def) {
  cout << prompt << (def ? " (Y/n): " : " (y/N): ");
  string s;
  if (!readLine(s) || s.empty())
    return def;
  return s[0] == 'y' || s[0] == 'Y' || s[0] == 'd' || s[0] == 'D';
}

// Character c in an aligned row: a single sign, so that the alignment is kept.
char cell(char c) {
  unsigned char u = (unsigned char)c;
  return (u >= 32 && u < 127) ? c : (u == '\n' ? '/' : '?');
}

// Character c between quotes, for explanations.
string quoted(char c) {
  unsigned char u = (unsigned char)c;
  if (u >= 32 && u < 127)
    return string("'") + c + "'";
  char buf[16];
  if (u == '\n')
    return "'\\n'";
  if (u == '\t')
    return "'\\t'";
  snprintf(buf, sizeof buf, "'\\x%02X'", u);
  return buf;
}

string shown(const string &s, size_t limit) {
  string r;
  for (size_t i = 0; i < s.size() && i < limit; i++)
    r += cell(s[i]);
  if (s.size() > limit)
    r += "...";
  return r;
}

// "1 occurrence", "5 occurrences": the singular only for 1.
string countOf(long long n, const string &one, const string &many) {
  string word = n == 1 ? one : many;
  return to_string(n) + " " + word;
}

string fixed3(double x) {
  ostringstream o;
  o.setf(ios::fixed);
  o.precision(x < 0.01 ? 5 : x < 1 ? 4 : 3);
  o << x;
  return o.str();
}

string ratio2(double a, double b) {
  if (a <= 0 || b <= 0)
    return "";
  ostringstream o;
  o.setf(ios::fixed);
  o.precision(2);
  o << a / b;
  return o.str();
}

string right(const string &s, size_t w) {
  return s.size() >= w ? s : string(w - s.size(), ' ') + s;
}

string left(const string &s, size_t w) {
  return s.size() >= w ? s : s + string(w - s.size(), ' ');
}

string trim(const string &s) {
  size_t a = s.find_first_not_of(" \t"), b = s.find_last_not_of(" \t");
  return a == string::npos ? "" : s.substr(a, b - a + 1);
}

// "n m" on one line: two natural numbers, as in the file Input.in in the ADS
// git.
bool twoNumbers(const string &s, long long &a, long long &b) {
  istringstream in(s);
  string extra;
  if (!(in >> a >> b) || (in >> extra))
    return false;
  return a >= 0 && b >= 0 &&
         s.find_first_not_of(" \t0123456789") == string::npos;
}

// File format: empty lines and lines starting with # or // are ignored; the
// first line may be "n m" (the lengths, as in the ADS git), followed by a line
// with the text and a line with the pattern.
bool loadFile(const string &name, Data &d, string &err) {
  string actualName = name;
  ifstream f(actualName.c_str(), ios::binary);
  if (!f && name.find('/') == string::npos && name.find('\\') == string::npos) {
    const string candidates[] = {"KMP/" + name, "../KMP/" + name};
    for (const string &cand : candidates) {
      f.clear();
      f.open(cand.c_str(), ios::binary);
      if (f) {
        actualName = cand;
        break;
      }
    }
  }
  if (!f) {
    err = "the file \"" + name + "\" cannot be opened";
    return false;
  }
  vector<string> lines;
  vector<int> lineNo;
  string s;
  int no = 0;
  while (getline(f, s)) {
    no++;
    if (!s.empty() && s[s.size() - 1] == '\r')
      s.erase(s.size() - 1);
    string trimmed = trim(s);
    if (trimmed.empty() || trimmed[0] == '#' || trimmed.rfind("//", 0) == 0)
      continue;
    lines.push_back(s);
    lineNo.push_back(no);
  }
  long long n = 0, m = 0;
  size_t first = 0;
  bool header = lines.size() >= 3 && twoNumbers(lines[0], n, m);
  if (header)
    first = 1;

  if (lines.size() < first + 2) {
    err = lines.size() == first
              ? "the file does not contain the text and the pattern"
              : "the pattern is missing: nothing follows line " +
                    to_string(lineNo.back()) + " (the text)";
    return false;
  }
  if (lines.size() > first + 2) {
    err = "line " + to_string(lineNo[first + 2]) +
          ": nothing is expected after the pattern (line " +
          to_string(lineNo[first + 1]) + ")";
    return false;
  }

  d.text = lines[first];
  d.pattern = lines[first + 1];
  d.source = actualName;

  if (header &&
      (n != (long long)d.text.size() || m != (long long)d.pattern.size()))
    cout << " Warning, line " << lineNo[0] << ": the declared lengths (" << n
         << "," << m << ") differ from the real ones (" << d.text.size() << ","
         << d.pattern.size() << "); the real lengths are used.\n";

  return true;
}

bool loadWholeFile(const string &name, string &text, string &err) {
  ifstream f(name.c_str(), ios::binary);
  if (!f) {
    err = "the file \"" + name + "\" cannot be opened";
    return false;
  }
  ostringstream all;
  all << f.rdbuf();
  text = all.str();
  if (!text.empty() && text.back() == '\n')
    text.pop_back();
  if (!text.empty() && text.back() == '\r')
    text.pop_back();
  if (text.empty()) {
    err = "the file is empty";
    return false;
  }
  return true;
}

bool saveFile(const string &name, const Data &d, string &err) {
  if (d.text.find('\n') != string::npos ||
      d.pattern.find('\n') != string::npos) {
    err = "the text has several lines; the file format needs the text on a "
          "single line";
    return false;
  }
  ofstream f(name.c_str(), ios::binary);
  if (!f) {
    err = "the file \"" + name + "\" cannot be created";
    return false;
  }
  f << "# text and pattern for kmp.cpp: the lengths, the text, the pattern\n";
  f << d.text.size() << " " << d.pattern.size() << "\n"
    << d.text << "\n"
    << d.pattern << "\n";
  return true;
}

// The xorshift32 generator (Marsaglia, 2003): the same seed gives the same text
// on any platform.
struct Rng {
  uint32_t x;
  explicit Rng(uint32_t seed) : x(seed ? seed : 2463534242u) {}
  uint32_t next() {
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    return x;
  }
  int range(int a, int b) { return a + (int)(next() % (uint32_t)(b - a + 1)); }
};

void randomText(Rng &rng, const string &alphabet, int n, int m, bool fromText,
                Data &d) {
  int sigma = (int)alphabet.size();
  d.text.clear();
  d.pattern.clear();
  for (int i = 0; i < n; i++)
    d.text += alphabet[(size_t)rng.range(0, sigma - 1)];
  if (fromText && m <= n)
    d.pattern = d.text.substr((size_t)rng.range(0, n - m), (size_t)m);
  else
    for (int j = 0; j < m; j++)
      d.pattern += alphabet[(size_t)rng.range(0, sigma - 1)];
}

// The worst case for brute force: the text aaa...a and the pattern aa...ab.
void worstCase(int n, int m, Data &d) {
  d.text.assign((size_t)n, 'a');
  d.pattern.assign((size_t)(m - 1), 'a');
  d.pattern += 'b';
}

// The Fibonacci word abaababaabaab...: F1=a, F2=ab, Fk = F(k-1) F(k-2).
string fibonacciWord(int n) {
  string a = "a", b = "ab";
  while ((int)b.size() < n) {
    string c = b + a;
    a = b;
    b = c;
  }
  return b.substr(0, (size_t)n);
}

// ======================= displays =======================

void printRuler(int n, int indent) {
  string tens((size_t)indent, ' '), units((size_t)indent, ' ');
  for (int i = 0; i < n; i++) {
    tens += (i % 10 == 0) ? (char)('0' + (i / 10) % 10) : ' ';
    units += (char)('0' + i % 10);
  }
  cout << tens << "\n" << units << "\n";
}

void printPositions(const vector<int> &found, int m) {
  if (found.empty()) {
    cout << " The pattern does not occur in the text.\n";
    return;
  }
  cout << " " << countOf((long long)found.size(), "occurrence", "occurrences")
       << (found.size() == 1 ? ", at position: " : ", at positions: ");
  for (size_t k = 0; k < found.size() && k < 30; k++)
    cout << (k ? ", " : "") << found[k];
  if (found.size() > 30)
    cout << ", ...";
  cout << "\n";
  if (found.size() <= 5)
    for (size_t k = 0; k < found.size(); k++)
      cout << "   position " << found[k] << ": characters " << found[k] << ".."
           << found[k] + m - 1 << "\n";
}

void showData(const Data &d) {
  int n = (int)d.text.size(), m = (int)d.pattern.size();
  cout << "\nThe text (n = " << n << "):\n";
  if (n <= 100) {
    printRuler(n, 1);
    cout << " " << shown(d.text, (size_t)n) << "\n";
  } else
    cout << " " << shown(d.text, 100) << "\n";
  cout << "The pattern (m = " << m << "): " << shown(d.pattern, 200) << "\n";

  if (m == 0) {
    cout << "\nThe pattern is empty.\n";
    return;
  }

  long long c = 0;
  vector<int> pi = prefixFunction(d.pattern, c);
  int shownM = m < 40 ? m : 40;
  cout << "\nThe prefix function" << (m > 40 ? " (the first 40 values)" : "")
       << ": \n q    ";
  for (int q = 0; q < shownM; q++)
    printf("%3d", q);
  cout << "\n P[q] ";
  for (int q = 0; q < shownM; q++)
    printf("%3c", cell(d.pattern[(size_t)q]));
  cout << "\n pi[q]";
  for (int q = 0; q < shownM; q++)
    printf("%3d", pi[(size_t)q]);

  cout << "\n\nThe borders of the pattern, longest first: ";
  int b = pi[(size_t)m - 1];
  if (b == 0)
    cout << "it has no nonempty proper border";
  while (b > 0) {
    cout << "\"" << shown(d.pattern.substr(0, (size_t)b), 30) << "\" (" << b
         << ")";
    b = pi[(size_t)b - 1];
    if (b)
      cout << ", ";
  }
  int p = m - pi[(size_t)m - 1];
  cout << "\nThe smallest period: " << p
       << (m % p == 0 && p < m
               ? " (the pattern is a power of its prefix of length " +
                     to_string(p) + ")"
               : "")
       << "\n";
}

const int TRACE_N = 300, TRACE_M = 60;

bool traceAllowed(const Data &d, bool needText) {
  if ((int)d.pattern.size() > TRACE_M ||
      (needText && (int)d.text.size() > TRACE_N)) {
    cout << " Step by step is shown only for texts of at most " << TRACE_N
         << " characters and patterns of at most " << TRACE_M
         << " characters.\n";
    return false;
  }
  return true;
}

void tracePrefix(const string &P) {
  if (P.empty()) {
    cout << " Empty pattern.\n";
    return;
  }
  int m = (int)P.size();
  vector<int> pi((size_t)m, 0);
  long long comparisons = 0;
  int k = 0;

  cout << "\nThe prefix function of the pattern \"" << shown(P, (size_t)m)
       << "\" (m = " << m << ")\n";
  cout << "pi[0] = 0: the one-character prefix has no proper border.\n";

  for (int q = 1; q < m; q++) {
    cout << "\nq = " << q << ", the prefix \""
         << shown(P.substr(0, (size_t)q + 1), (size_t)m)
         << "\"; the previous border has k = " << k << "\n";
    while (true) {
      comparisons++;
      cout << "  " << string((size_t)q, ' ') << "q\n";
      cout << "  " << shown(P, (size_t)m) << "\n";
      cout << "  " << string((size_t)(q - k), ' ')
           << shown(P.substr(0, (size_t)k + 1), (size_t)m) << "\n";
      cout << "  " << string((size_t)q, ' ') << "k\n";

      if (P[(size_t)k] == P[(size_t)q]) {
        cout << "  P[" << k << "] = " << quoted(P[(size_t)k]) << " == P[" << q
             << "] = " << quoted(P[(size_t)q])
             << " -> the border is extended, k = " << k + 1 << "\n";
        k++;
        break;
      }
      if (k == 0) {
        cout << "  P[0] = " << quoted(P[0]) << " != P[" << q
             << "] = " << quoted(P[(size_t)q]) << " -> k stays 0\n";
        break;
      }
      cout << "  P[" << k << "] = " << quoted(P[(size_t)k]) << " != P[" << q
           << "] = " << quoted(P[(size_t)q]) << " -> k = pi[" << k - 1
           << "] = " << pi[(size_t)k - 1] << "\n";
      k = pi[(size_t)k - 1];
    }
    pi[(size_t)q] = k;
    cout << "pi[" << q << "] = " << k << "\n";
  }

  cout << "\npi = [";
  for (int q = 0; q < m; q++)
    cout << (q ? " " : "") << pi[(size_t)q];
  cout << "], " << countOf(comparisons, "comparison", "comparisons")
       << " (at most 2(m - 1) = " << 2 * (m - 1) << ").\n";
}

void traceKmp(const string &T, const string &P) {
  if (P.empty()) {
    cout << " Empty pattern.\n";
    return;
  }
  int n = (int)T.size(), m = (int)P.size();
  long long c = 0;
  vector<int> pi = prefixFunction(P, c), found;
  long long comparisons = 0;
  int k = 0, step = 0;

  cout << "\nThe KMP search; pi = [";
  for (int q = 0; q < m; q++)
    cout << (q ? " " : "") << pi[(size_t)q];
  cout << "]\n";

  for (int i = 0; i < n; i++) {
    while (true) {
      comparisons++;
      step++;
      int s = i - k; // the current shift of the pattern
      cout << "\nStep " << step << ": i = " << i << ", k = " << k
           << ", shift s = " << s << "\n";
      cout << "  T: " << shown(T, (size_t)n) << "\n";
      cout << "  P: " << string((size_t)s, ' ') << shown(P, (size_t)m) << "\n";
      cout << "     " << string((size_t)i, ' ') << "^\n";

      if (P[(size_t)k] == T[(size_t)i]) {
        cout << "  T[" << i << "] = " << quoted(T[(size_t)i]) << " == P[" << k
             << "] = " << quoted(P[(size_t)k]) << " -> k = " << k + 1 << "\n";
        k++;
        break;
      }
      if (k == 0) {
        cout << "  T[" << i << "] = " << quoted(T[(size_t)i])
             << " != P[0] = " << quoted(P[0])
             << " -> the pattern moves on to shift " << s + 1 << "\n";
        break;
      }
      cout << "  T[" << i << "] = " << quoted(T[(size_t)i]) << " != P[" << k
           << "] = " << quoted(P[(size_t)k]) << " -> k = pi[" << k - 1
           << "] = " << pi[(size_t)k - 1] << ", the pattern slides by "
           << k - pi[(size_t)k - 1] << "\n";
      k = pi[(size_t)k - 1];
    }
    if (k == m) {
      found.push_back(i - m + 1);
      cout << "  ** Occurrence at position " << i - m + 1 << " (characters "
           << i - m + 1 << ".." << i << "); k = pi[" << m - 1
           << "] = " << pi[(size_t)m - 1] << "\n";
      k = pi[(size_t)m - 1];
    }
  }
  cout << "\nDone: " << countOf(comparisons, "comparison", "comparisons")
       << ".\n";
  printPositions(found, m);
}

void showDFA(const DFA &A, const string &P) {
  int W = A.m + 1;
  cout << "\nAutomaton of \"" << shown(P, 60)
       << "\": " << countOf(W, "state", "states") << ", "
       << countOf(A.R, "letter", "letters") << "\n";
  if (A.m > 30) {
    cout << " Table shown only for m <= 30.\n";
    return;
  }
  cout << "  j    ";
  for (int j = 0; j < W; j++)
    printf("%3d", j);
  cout << "\n P[j]  ";
  for (int j = 0; j < A.m; j++)
    printf("%3c", cell(P[(size_t)j]));
  cout << "\n";
  for (int r = 1; r < A.R; r++) {
    printf(" %-7s", quoted(A.letters[(size_t)r]).c_str());
    for (int j = 0; j < W; j++)
      printf("%3d", A.go(r, j));
    cout << "\n";
  }
  printf(" %-7s", "other");
  for (int j = 0; j < W; j++)
    printf("%3d", A.go(0, j));
  cout << "\n";
}

void traceDFA(const string &T, const DFA &A) {
  if (A.m == 0)
    return;
  int n = (int)T.size(), W = A.m + 1, j = 0;
  vector<int> found;
  cout << "\nSearch with automaton:\n";
  for (int i = 0; i < n; i++) {
    int r = A.code[(unsigned char)T[(size_t)i]];
    int to = A.next[(size_t)r * (size_t)W + (size_t)j];
    cout << "i=" << i << ": T[" << i << "]=" << quoted(T[(size_t)i])
         << ", state " << j << " -> " << to << "\n";
    j = to;
    if (j == A.m) {
      found.push_back(i - A.m + 1);
      cout << "  ** occurrence at position " << i - A.m + 1 << "\n";
    }
  }
  printPositions(found, A.m);
}

// ==================== experiments & testing ====================

volatile long long sink = 0;

template <class F> double timeMs(F f) {
  typedef chrono::steady_clock Clock;
  int runs = 0;
  double total = 0;
  do {
    Clock::time_point t0 = Clock::now();
    f();
    total += chrono::duration<double, milli>(Clock::now() - t0).count();
    runs++;
  } while (total < 200 && runs < 1000);
  return total / runs;
}

const long long DFA_CELLS = 50000000;

bool dfaFits(const string &P) {
  bool used[256] = {false};
  int R = 1;
  for (size_t j = 0; j < P.size(); j++)
    if (!used[(unsigned char)P[j]]) {
      used[(unsigned char)P[j]] = true;
      R++;
    }
  return (long long)R * ((long long)P.size() + 1) <= DFA_CELLS;
}

void compareAll(const Data &d) {
  const string &T = d.text;
  const string &P = d.pattern;
  long long cb = 0, cp = 0, ck = 0, cells = 0, tr = 0;
  vector<int> fb = bruteForce(T, P, cb);
  vector<int> pi = prefixFunction(P, cp);
  vector<int> fk = kmpSearch(T, P, pi, ck);
  bool dfaOk = dfaFits(P);
  vector<int> fd;
  DFA A;
  if (dfaOk) {
    A = buildDFA(P, cells);
    fd = dfaSearch(T, A, tr);
  }

  cout << "\nn=" << T.size() << ", m=" << P.size() << "\n";
  printPositions(fk, (int)P.size());

  double tb = timeMs([&]() {
    long long c = 0;
    sink += (long long)bruteForce(T, P, c).size();
  });
  double tk = timeMs([&]() {
    long long c = 0;
    vector<int> p = prefixFunction(P, c);
    sink += (long long)kmpSearch(T, P, p, c).size();
  });

  cout << "\n"
       << left("Method", 16) << right("Matches", 10)
       << right("Comparisons", 24) << right("Time (ms)", 12) << "\n";
  cout << left("Brute force", 16) << right(to_string(fb.size()), 10)
       << right(to_string(cb), 24) << right(fixed3(tb), 12) << "\n";
  cout << left("KMP", 16) << right(to_string(fk.size()), 10)
       << right(to_string(cp + ck), 24) << right(fixed3(tk), 12) << "\n";

  if (dfaOk) {
    double td = timeMs([&]() {
      long long c = 0;
      DFA B = buildDFA(P, c);
      sink += (long long)dfaSearch(T, B, c).size();
    });
    cout << left("Automaton", 16) << right(to_string(fd.size()), 10)
         << right("transitions: " + to_string(tr), 24)
         << right(fixed3(td), 12) << "\n";
  }

  bool same = fb == fk && (!dfaOk || fd == fk);
  cout << (same ? "\nAll methods agree.\n" : "\nERROR!\n");
}

void doubling() {
  cout << "\nKind: 1 = worst case, 2 = random, 3 = Fibonacci\n";
  int kind = (int)readNumber("Kind", 1, 3, 1);
  string alphabet = "ab";
  if (kind == 2) {
    cout << "Alphabet [ab]: ";
    string s;
    if (readLine(s) && !trim(s).empty())
      alphabet = trim(s);
  }
  int n0 = (int)readNumber("Initial n", 100, 10000000, 20000);
  int count = (int)readNumber("Doublings", 1, 12, 5);
  int ratio = (int)readNumber("Ratio n/m", 1, 1000000, 100);
  uint32_t seed = (uint32_t)readNumber("Seed", 0, 4294967295LL, 2026);

  ofstream csv("doubling_kmp.csv");
  csv << "n,m,brute_ms,kmp_ms,dfa_ms,brute_cmp,kmp_cmp\n";

  cout << "\n"
       << right("n", 10) << right("m", 9) << right("Brute (ms)", 13)
       << right("Ratio", 8) << right("KMP (ms)", 13) << right("Ratio", 8)
       << right("DFA (ms)", 13) << right("Ratio", 8) << "\n";

  double pb = 0, pk = 0, pd = 0;
  Rng rng(seed);

  for (int t = 0; t <= count; t++) {
    long long n = (long long)n0 << t;
    if (n > 200000000)
      break;
    int m = (int)(n / ratio > 0 ? n / ratio : 1);
    Data d;
    if (kind == 1)
      worstCase((int)n, m, d);
    else if (kind == 2)
      randomText(rng, alphabet, (int)n, m, true, d);
    else {
      d.text = fibonacciWord((int)n);
      d.pattern = d.text.substr(0, (size_t)m);
    }

    long long cb = 0, ck = 0;
    bool doBrute = kind != 1 || (n - m + 1) * (long long)m <= 5000000000LL;

    double tb = doBrute ? timeMs([&]() {
      cb = 0;
      sink += (long long)bruteForce(d.text, d.pattern, cb).size();
    })
                        : -1;
    double tk = timeMs([&]() {
      ck = 0;
      vector<int> p = prefixFunction(d.pattern, ck);
      sink += (long long)kmpSearch(d.text, d.pattern, p, ck).size();
    });
    double td = dfaFits(d.pattern) ? timeMs([&]() {
      long long c = 0;
      DFA B = buildDFA(d.pattern, c);
      sink += (long long)dfaSearch(d.text, B, c).size();
    })
                                   : -1;

    cout << right(to_string(n), 10) << right(to_string(m), 9)
         << right(tb > 0 ? fixed3(tb) : "-", 13) << right(ratio2(tb, pb), 8)
         << right(fixed3(tk), 13) << right(ratio2(tk, pk), 8)
         << right(td > 0 ? fixed3(td) : "-", 13) << right(ratio2(td, pd), 8)
         << "\n";

    csv << n << "," << m << "," << (tb > 0 ? to_string(tb) : "") << "," << tk
        << "," << (td > 0 ? to_string(td) : "") << ","
        << (doBrute ? to_string(cb) : "") << "," << ck << "\n";

    pb = tb;
    pk = tk;
    pd = td;
  }
  cout << "Saved doubling_kmp.csv.\n";
}

void selfTest() {
  int tests = (int)readNumber("Tests", 1, 10000000, 100000);
  uint32_t seed = (uint32_t)readNumber("Seed", 0, 4294967295LL, 1);
  Rng rng(seed);
  const string alpha[] = {"a", "ab", "01", "abc", "ACGT"};
  for (int t = 1; t <= tests; t++) {
    string alphabet = alpha[rng.range(0, 4)];
    int n = rng.range(0, 40), m = rng.range(1, 8);
    Data d;
    randomText(rng, alphabet, n, m, rng.range(0, 1) == 1, d);
    long long c = 0, cells = 0;
    vector<int> fb = bruteForce(d.text, d.pattern, c);
    vector<int> pi = prefixFunction(d.pattern, c);
    vector<int> fk = kmpSearch(d.text, d.pattern, pi, c);
    DFA A = buildDFA(d.pattern, cells);
    vector<int> fd = dfaSearch(d.text, A, c);

    bool piOk = true;
    for (int q = 0; q < m && piOk; q++) {
      int best = 0;
      for (int b = 1; b <= q; b++)
        if (d.pattern.compare(0, (size_t)b, d.pattern, (size_t)(q - b + 1),
                              (size_t)b) == 0)
          best = b;
      piOk = (best == pi[(size_t)q]);
    }
    if (fb != fk || fb != fd || !piOk) {
      cout << "Test " << t << " failed\n";
      return;
    }
  }
  cout << "All " << tests << " tests passed.\n";
}

bool readText(const string &prompt, string &s) {
  cout << prompt;
  if (!readLine(s))
    return false;
  return !s.empty();
}

int main(int argc, char **argv) {
  Data d;
  d.text = "AABRAACADABRAACAADABRA";
  d.pattern = "AACAA";
  d.source = "default example";

  if (argc > 1) {
    string err;
    Data x;
    if (loadFile(argv[1], x, err))
      d = x;
    else
      cout << " Error: " << err << "\n";
  }

  while (!endOfInput) {
    cout << "\n=== KMP Substring Search ===\n"
         << "Text: " << d.text.size() << " chars | Pattern: " << d.pattern.size()
         << " chars (" << d.source << ")\n"
         << " 1. Read text and pattern\n 2. Load file\n 3. Load whole file\n"
         << " 4. Change pattern\n 5. Generate text\n 6. Save to file\n"
         << " 7. Show data\n 8. Trace prefix\n 9. Trace KMP\n"
         << "10. Compare all\n11. Show DFA\n12. Trace DFA\n"
         << "13. Doubling experiment\n14. Self test\n 0. Exit\n";

    int op = (int)readNumber("Option", 0, 14, 0);
    if (endOfInput || op == 0)
      break;

    string err;
    switch (op) {
    case 1: {
      Data x;
      if (readText("Text: ", x.text) && readText("Pattern: ", x.pattern)) {
        x.source = "keyboard";
        d = x;
        showData(d);
      }
      break;
    }
    case 2: {
      cout << "File [input.in]: ";
      string f;
      if (readLine(f)) {
        if (trim(f).empty())
          f = "input.in";
        Data x;
        if (loadFile(trim(f), x, err)) {
          d = x;
          showData(d);
        } else
          cout << " Error: " << err << "\n";
      }
      break;
    }
    case 3: {
      cout << "File: ";
      string f;
      if (readLine(f) && !trim(f).empty()) {
        Data x;
        if (loadWholeFile(trim(f), x.text, err) &&
            readText("Pattern: ", x.pattern)) {
          x.source = trim(f);
          d = x;
          showData(d);
        } else if (!err.empty())
          cout << " Error: " << err << "\n";
      }
      break;
    }
    case 4: {
      string p;
      if (readText("Pattern: ", p)) {
        d.pattern = p;
        showData(d);
      }
      break;
    }
    case 5: {
      int kind = (int)readNumber("Kind (1=random, 2=worst, 3=Fibonacci)", 1, 3, 1);
      int n = (int)readNumber("n", 1, 100000000, 40);
      int m = (int)readNumber("m", 1, n, n < 5 ? n : 5);
      Data x;
      if (kind == 1) {
        string a = "ab";
        Rng rng((uint32_t)readNumber("Seed", 0, 4294967295LL, 1));
        randomText(rng, a, n, m, true, x);
        x.source = "random";
      } else if (kind == 2) {
        worstCase(n, m, x);
        x.source = "worst case";
      } else {
        x.text = fibonacciWord(n);
        x.pattern = x.text.substr(0, (size_t)m);
        x.source = "Fibonacci";
      }
      d = x;
      showData(d);
      break;
    }
    case 6: {
      cout << "File [text_pattern.txt]: ";
      string f;
      if (readLine(f)) {
        if (trim(f).empty())
          f = "text_pattern.txt";
        if (saveFile(trim(f), d, err))
          cout << " Saved to " << trim(f) << ".\n";
        else
          cout << " Error: " << err << "\n";
      }
      break;
    }
    case 7:
      showData(d);
      break;
    case 8:
      if (traceAllowed(d, false))
        tracePrefix(d.pattern);
      break;
    case 9:
      if (traceAllowed(d, true))
        traceKmp(d.text, d.pattern);
      break;
    case 10:
      compareAll(d);
      break;
    case 11:
    case 12: {
      if (dfaFits(d.pattern)) {
        long long cells = 0;
        DFA A = buildDFA(d.pattern, cells);
        if (op == 11)
          showDFA(A, d.pattern);
        else if (traceAllowed(d, true))
          traceDFA(d.text, A);
      } else
        cout << " Pattern too large for DFA.\n";
      break;
    }
    case 13:
      doubling();
      break;
    case 14:
      selfTest();
      break;
    }
  }
  return 0;
}