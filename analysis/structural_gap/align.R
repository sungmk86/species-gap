# Global protein alignment used by 06_pocket_score.R.
# Same method as M1 of the MINDGap app: Needleman-Wunsch with affine gaps
# (Gotoh), BLOSUM62, gap open 10 / extend 0.5 (EMBOSS needle defaults; scores
# are doubled to keep integers). Written in C++ through Rcpp, compiled on first use.

blosum62_text <- "
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V  B  Z  X  *
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0 -2 -1  0 -4
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3 -1  0 -1 -4
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3  3  0 -1 -4
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3  4  1 -1 -4
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2 -4
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2  0  3 -1 -4
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3 -1 -2 -1 -4
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3  0  0 -1 -4
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3 -3 -3 -1 -4
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1 -4 -3 -1 -4
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2  0  1 -1 -4
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1 -3 -1 -1 -4
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1 -3 -3 -1 -4
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2 -2 -1 -2 -4
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2  0  0  0 -4
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0 -1 -1  0 -4
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3 -4 -3 -2 -4
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1 -3 -2 -1 -4
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4 -3 -2 -1 -4
B -2 -1  3  4 -3  0  1 -1  0 -3 -4  0 -3 -3 -2  0 -1 -4 -3 -3  4  1 -1 -4
Z -1  0  0  1 -3  3  4 -2  0 -3 -3  1 -1 -3 -1  0 -1 -3 -2 -2  1  4 -1 -4
X  0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2  0  0 -2 -1 -1 -1 -1 -1 -4
* -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4 -4  1
"
B62 <- as.matrix(read.table(text = blosum62_text, header = TRUE, check.names = FALSE, row.names = 1))
B62_alphabet <- paste(colnames(B62), collapse = "")

Rcpp::cppFunction('
List nw_align(std::string a, std::string b, IntegerMatrix S, std::string alphabet, int go, int ge) {
  const int n = a.size(), m = b.size();
  if ((double)(n + 1) * (m + 1) > 1.6e7) return List::create(_["ok"] = false);
  auto idx = [&](char c) { size_t p = alphabet.find(c); if (p == std::string::npos) p = alphabet.find(\'X\'); return (int)p; };
  std::vector<int> ia(n), ib(m);
  for (int i = 0; i < n; i++) ia[i] = idx(a[i]);
  for (int j = 0; j < m; j++) ib[j] = idx(b[j]);
  const int NEG = -100000000, W = m + 1;
  std::vector<int> M((n + 1) * W, NEG), X((n + 1) * W, NEG), Y((n + 1) * W, NEG);
  std::vector<unsigned char> tM((n + 1) * W, 0), tX((n + 1) * W, 0), tY((n + 1) * W, 0);
  M[0] = 0;
  for (int i = 1; i <= n; i++) { X[i * W] = -go - (i - 1) * ge; tX[i * W] = (i == 1) ? 0 : 1; }
  for (int j = 1; j <= m; j++) { Y[j] = -go - (j - 1) * ge; tY[j] = (j == 1) ? 0 : 2; }
  for (int i = 1; i <= n; i++) {
    for (int j = 1; j <= m; j++) {
      int k = i * W + j, d = (i - 1) * W + (j - 1), u = (i - 1) * W + j, l = i * W + (j - 1);
      // M: a_i aligned to b_j
      int best = M[d], from = 0;
      if (X[d] > best) { best = X[d]; from = 1; }
      if (Y[d] > best) { best = Y[d]; from = 2; }
      M[k] = best + S(ia[i - 1], ib[j - 1]); tM[k] = from;
      // X: a_i aligned to a gap
      int x0 = M[u] - go, x1 = X[u] - ge, x2 = Y[u] - go;
      if (x0 >= x1 && x0 >= x2) { X[k] = x0; tX[k] = 0; } else if (x1 >= x2) { X[k] = x1; tX[k] = 1; } else { X[k] = x2; tX[k] = 2; }
      // Y: b_j aligned to a gap
      int y0 = M[l] - go, y1 = X[l] - go, y2 = Y[l] - ge;
      if (y0 >= y1 && y0 >= y2) { Y[k] = y0; tY[k] = 0; } else if (y1 >= y2) { Y[k] = y1; tY[k] = 1; } else { Y[k] = y2; tY[k] = 2; }
    }
  }
  int i = n, j = m, k = n * W + m, state = 0, score = M[k];
  if (X[k] > score) { score = X[k]; state = 1; }
  if (Y[k] > score) { score = Y[k]; state = 2; }
  std::string ra, rb;
  while (i > 0 || j > 0) {
    k = i * W + j;
    if (state == 0) { int nx = tM[k]; ra += a[i - 1]; rb += b[j - 1]; i--; j--; state = nx; }
    else if (state == 1) { int nx = tX[k]; ra += a[i - 1]; rb += \'-\'; i--; state = nx; }
    else { int nx = tY[k]; ra += \'-\'; rb += b[j - 1]; j--; state = nx; }
  }
  std::reverse(ra.begin(), ra.end()); std::reverse(rb.begin(), rb.end());
  return List::create(_["ok"] = true, _["a"] = ra, _["b"] = rb, _["score"] = score);
}')

# Align two sequences. One row per alignment column: residues, type (same / similar = BLOSUM62 > 0 / different / gap) and positions in each sequence.
align_pair <- function(h, m) {
  S <- B62 * 2L; storage.mode(S) <- "integer"
  r <- nw_align(toupper(h), toupper(m), S, B62_alphabet, 20L, 1L)
  if (!isTRUE(r$ok)) return(NULL)
  a <- strsplit(r$a, "")[[1]]; b <- strsplit(r$b, "")[[1]]
  sim <- mapply(function(x, y) if (x == "-" || y == "-") NA_integer_ else B62[x, y], a, b)
  type <- ifelse(a == "-" | b == "-", "gap", ifelse(a == b, "same", ifelse(sim > 0, "similar", "different")))
  hpos <- cumsum(a != "-"); hpos[a == "-"] <- NA
  mpos <- cumsum(b != "-"); mpos[b == "-"] <- NA
  data.frame(col = seq_along(a), h = a, m = b, type = type, hpos = hpos, mpos = mpos, stringsAsFactors = FALSE)
}
