# Stored starting points, by name. A cell's `start` field is `default:<seed>`
# (inits = NULL, set.seed(seed) immediately before ctFit: the user's path),
# `zeros`, or `stored:<name>` for one of these. Each entry is a function of
# (npar, rawnames) so a start can be defined by parameter name as well as by
# value; a stored vector whose length is not npar is refused, never recycled.
#
# Supplying inits switches the prior warm-up off (ctJuliaBackend.R), so a
# stored start is never the default path.
#
# Provenance of the vectors (all raw scale, the raw layout of juliaFit at
# 2026-09-24, npar 11 for families A-C, 9 for D, N and S):
#   anomS1_spurious  AnomAuth S1 'gated_zeros' fit; anomS2_spurious the S2
#                    'gated_seed2' fit -- the stored spurious Laplace maxima
#                    of review/LAPLACE-gated-gaps-2026-09-24.md section 3b
#                    (lapdef/M5_S1.rds, M5_S2.rds in session 00fd0b41).
#   hist_<config>    the best-known estimate for that config: the estimate
#                    with the highest penalised exact log likelihood that any
#                    floor reached from any start in the gaps sweeps M1 to M5
#                    (g2/res/final/out, softcut-3.5 reference), or, where a
#                    later bench run beat it, that run's estimate: N1 moved
#                    to the quadrature correction's end point in the baseline
#                    at juliaFit 908b068d, and A1, A14, B2, B8, C2, C8, D1, D3
#                    and N3 to bench cells' end points that scored higher at
#                    juliaFit e6c85527 (2026-12-07). Its value, and which fit
#                    it came from, are in references.csv.

BENCH_STARTS <- list(
  flatdrift8 = function(npar, rawnames) {
    # test-julia-convergence.R: drift inside its own transform's flat region.
    v <- rep(0, npar)
    hit <- which(rawnames == "drift")
    if (length(hit) != 1L) stop("flatdrift8 needs exactly one raw parameter named drift")
    v[hit] <- 8
    v
  },
  anomS1_spurious = function(npar, rawnames) .bench_fixed(c(
    c(0.2594856522638761, 5.3257409918419176, -6.0265586198841987, -1.1534740666333883, 
    0.0043894005909815466, -0.99595729559154345, 1.0201002138790745, -2.1416595716397064, 
    0.506005506505948)), npar),
  anomS2_spurious = function(npar, rawnames) .bench_fixed(c(
    c(0.26138160257507836, 5.6369503837343053, -4.8291200586487042, -1.1666413730068887, 
    0.0031223268411726206, -0.99073669620635796, 1.1091302032058568, -2.1557926624457751, 
    0.65897461428693715)), npar),
  hist_gA1 = function(npar, rawnames) .bench_fixed(c(
    0.11312725011067912, 1.2325163543238773, -6.1971789945330675,
    -1.0362189748688042, 0.24277399680829354, -0.46187255225609669,
    0.89780721646034523, -0.33227032914250443, 0.89015949658571514,
    1.0383453074446793, -0.17774047964436182), npar),
  hist_gA10 = function(npar, rawnames) .bench_fixed(c(
    c(0.11049892358772781, 0.66121943451236831, -2.6676946800937524, -1.0563068070995463, 
    0.24985920048607935, -0.40261408400024978, 1.672741517625542, -0.19732460936350232, 
    0.10756440228513785, 0.60803188726199864, 0.11353953725529531)), npar),
  hist_gA14 = function(npar, rawnames) .bench_fixed(c(
    0.11415939150648594, 2.5704030726906053, -3.4086399059030876,
    -1.0437654642697622, 0.23703110799439731, -0.40110103062211327,
    1.9169258613073183, -0.19921668798559988, 0.25070861641866393,
    0.64127398183840922, 0.26688152002927962), npar),
  hist_gB1 = function(npar, rawnames) .bench_fixed(c(
    c(0.20092881726473197, -0.76900023506252002, 0.93359208550670925, -4.2034272359772702, 
    0.2524385812096458, -0.62719269619845752, 0.16693001660611556, -0.56931670343952312, 
    0.72652269929563862, 0.40401823926194158, -0.52933204295252034)), npar),
  hist_gB2 = function(npar, rawnames) .bench_fixed(c(
    0.20368300930479716, 0.29810421088433775, 0.13192506469070639,
    -1.2685623647272217, 0.12274397190267033, -0.52983910501627385,
    1.0621730207595066, -0.73284380908453173, -0.17737292044138592,
    -0.18832633858758138, -0.37331736372725183), npar),
  hist_gB8 = function(npar, rawnames) .bench_fixed(c(
    0.20561778052795873, 0.43782074077987165, -1.0800558654796348,
    -1.2491201541652377, 0.11756445552708182, -0.56462924434171091,
    1.3434214461979377, -0.73613760701082653, 0.037883819803015174,
    -0.13130041607541501, 0.0022097621284539746), npar),
  hist_gC1 = function(npar, rawnames) .bench_fixed(c(
    c(0.20594548502855414, -0.30942045927055611, -1.14154522860593, -0.012533808577554702, 
    0.18092870063159344, -0.73257213510680419, 0.47729913926703393, -0.77429507409385623, 
    0.74291381723500682, 0.30431761924383643, -0.61591076957014623)), npar),
  hist_gC2 = function(npar, rawnames) .bench_fixed(c(
    0.19373129231588482, 0.090905711960255778, -3.0495539267212353,
    0.31733714141514419, 0.15054726831647025, -0.46374136968967722,
    0.52227885919323913, -0.62479839633069312, -0.34416494306362244,
    -0.19028737079134528, -0.40956734157633767), npar),
  hist_gC8 = function(npar, rawnames) .bench_fixed(c(
    0.20521180236006284, 0.25094371073603794, -1.3888332484524766,
    -0.9790891259010357, 0.13230766360685642, -0.60730415151145423,
    1.2472576772392772, -0.69334277618361484, 0.065699577282457525,
    -0.09596908184773198, -0.12381370004960984), npar),
  hist_gD1 = function(npar, rawnames) .bench_fixed(c(
    0.030630480455179864, 1.4801282920354226, -1.0979364226942723,
    0.023387534769199584, -0.063038312726518081, -0.0027215779446127042,
    0.38796293033771723, -0.77321715388502477, -0.073764550059972844), npar),
  hist_gD3 = function(npar, rawnames) .bench_fixed(c(
    0.0074408355526386456, 1.5823176686958582, -1.089953571729771,
    0.05030338285712891, -0.049057380825297182, 0.017133691563555362,
    1.1297016370054618, -0.76732623861879812, -0.28925243371905507), npar),
  hist_gN1 = function(npar, rawnames) .bench_fixed(c(
    0.00084277014506071014, 0.82568870030613983, -1.4584181439567172,
    -1.0586076147804897, 0.11007082134305893, 0.85792501230460527,
    -0.70293114732091244, 0.068254061777958883, -0.8741491301466835), npar),
  hist_gN2 = function(npar, rawnames) .bench_fixed(c(
    c(0.019128203266238316, 1.0684132639300874, -1.5531756554504557, -1.0286111062364121, 
    0.22228457814177663, 0.98813806434605522, -0.74298592046876055, 0.25885483672415527, 
    -0.86117819635117954)), npar),
  hist_gN3 = function(npar, rawnames) .bench_fixed(c(
    0.0095989198039933936, 0.50349873286180435, -1.4544668875268703,
    -1.1030933755188992, 0.19274662101358445, 1.0496424125143322,
    -0.51935044105166384, 0.37926952444536188, -0.74366241005266964), npar),
  hist_gN4 = function(npar, rawnames) .bench_fixed(c(
    c(-0.00019522346110405003, 1.265836328627898, -1.4449780754499084, -1.072623533610545, 
    0.20668858864472064, 0.72543396096273927, -0.57715176395926127, 0.56965760969365886, 
    -0.84169807974452915)), npar),
  hist_anomS1 = function(npar, rawnames) .bench_fixed(c(
    c(0.25841485579787438, 3.9344502667419685, -2.0669563608701198, -1.1697546347293633, 
    0.0070872082449264292, -0.98701235022892519, -4.4929536447377387, -6.6331247233414095, 
    1.3231526865941474e-06)), npar),
  hist_anomS2 = function(npar, rawnames) .bench_fixed(c(
    c(0.26051551402977685, 4.631709070752807, -2.1001569771203314, -1.1807685800451622, 
    0.0036940185321996453, -0.98858955673283333, -4.4734710616139584, -6.9161636212329292, 
    6.4754681921140952e-06)), npar)
)

.bench_fixed <- function(v, npar) {
  if (length(v) != npar) stop("stored start has ", length(v), " values; the model has ",
    npar, " raw parameters")
  v
}

bench_start <- function(start, npar, rawnames) {
  if (identical(start, "zeros")) return(list(inits = rep(0, npar), seed = 1L))
  if (grepl("^default:[0-9]+$", start))
    return(list(inits = NULL, seed = as.integer(sub("^default:", "", start))))
  if (grepl("^stored:", start)) {
    nm <- sub("^stored:", "", start)
    f <- BENCH_STARTS[[nm]]
    if (is.null(f)) stop("no stored start named ", nm)
    return(list(inits = f(npar, rawnames), seed = 1L))
  }
  stop("start must be default:<seed>, zeros or stored:<name>, not ", start)
}
