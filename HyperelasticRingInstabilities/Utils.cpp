#include <random>
#include <array>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <vector>
#include <string>

#include "hl_LinearSolver_Direct_MUMPS.h"
#include "hl_Parser.h"
#include "hl_UnstructGmshMeshGenerator.h"

#include "Physics.h"
#include "Utils.h"

using namespace hiperlife;

hiperlife::SmartPtr<hiperlife::NewtonRaphsonNonlinearSolver> CreateSolver(
        hiperlife::SmartPtr<hiperlife::HiPerProblem>& problem,
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, const std::string& lineSearch)
{
    SmartPtr<LinearSolver> linSolver;
    linSolver = Create<MUMPSDirectLinearSolver>();
    linSolver->setHiPerProblem(problem);
    linSolver->setDefaultParameters();
    linSolver->setVerbosity(MUMPSDirectLinearSolver::Verbosity::None);
    linSolver->Update();

    SmartPtr<NewtonRaphsonNonlinearSolver> nonlinSolver = Create<NewtonRaphsonNonlinearSolver>();
    nonlinSolver->setLinearSolver(linSolver);
    nonlinSolver->setResTolerance(1.E-8);
    nonlinSolver->setSolTolerance(1.E-8);
    nonlinSolver->setConvRelTolerance(false);
    nonlinSolver->setMaxNumIterations(paramStr->getIntParameter(Params::solMaxIters));
    nonlinSolver->setResMaximum(1e5);
    nonlinSolver->setPrintIntermInfo(true);
    if (lineSearch == "energy")
        nonlinSolver->setLineSearchEnergyMethod("Rayleighian");
    else if (lineSearch == "residual")
        nonlinSolver->setLineSearch(true);
    else if (lineSearch == "none")
        nonlinSolver->setLineSearch(false);
    else
        throw std::runtime_error("Unknown line search method: " + lineSearch);
    nonlinSolver->Update();

    return nonlinSolver;
}


hiperlife::SmartPtr<hiperlife::ParamStructure> ProcessParameters(int argc, char *argv[])
{
    if (argc == 1)
        return ReadParamsFromCommandLine<Params>();

    const bool file = std::string(argv[1]).compare(0, 2, "--") != 0;
    SmartPtr<ParamStructure> readParams = file ? ReadParamsFromConfigFileAndCommandLine<Params>()
                                               : ReadParamsFromCommandLine<Params>();

    return readParams;
}

hiperlife::SmartPtr<hiperlife::DOFsHandler> CreateInitialProblemRing2D(
        hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, BasisFuncType bfs, bool withDamage)
{
    using namespace hiperlife;

    SmartPtr<UnstructGmshMeshGenerator> meshCreator = Create<UnstructGmshMeshGenerator>();
    if (bfs == BasisFuncType::SubdivSurfs)
        meshCreator->setMesh(ElemType::Triang, hiperlife::BasisFuncType::SubdivSurfs, 2);
    else if (bfs == BasisFuncType::Lagrangian)
        meshCreator->setMesh(ElemType::Triang, hiperlife::BasisFuncType::Lagrangian, 1);
    else
        throw std::runtime_error("bfs: " + str(bfs) + " not implemented for annulus geometry");

    const double thickness = paramStr->getRealParameter(Params::thickness);
    meshCreator->genAnnulus(1.0 - thickness, 1.0, paramStr->getRealParameter(Params::meshH));

    SmartPtr<DistributedMesh> mesh = Create<DistributedMesh>();
    mesh->setMesh(meshCreator);
    mesh->setBalanceMesh(true);
    mesh->setElementLocatorEngine(ElementLocatorEngine::BoundingVolumeHierarchy);
    mesh->Update();

    SmartPtr<DOFsHandler> dofHand = Create<DOFsHandler>(mesh);
    dofHand->setNameTag("dofHandS");
    if (withDamage)
    {
        dofHand->setDOFs({"Ux", "Uy", "d"});
        dofHand->setNodeAuxF({"xR", "yR", "xS", "yS", "dmin"});
    }
    else
    {
        dofHand->setDOFs({"Ux", "Uy"});
        dofHand->setNodeAuxF({"xR", "yR", "xS", "yS"});
    }
    dofHand->setElemAuxF({"Rayleighian", "RayleighianElastic", "ViscousEnergy", "J", "Im2", "phi", "NoisyIc", "MeshQuality"});

    dofHand->Update();

    std::random_device rd;
    std::mt19937 rng(rd());
    const double IcNoise  = paramStr->getRealParameter(Params::IcNoise);
    std::uniform_real_distribution<double> dist(-IcNoise, IcNoise);
    const double Ic  = paramStr->getRealParameter(Params::Ic);
    for (int e = 0; e < dofHand->mesh->loc_nElem(); e++)
    {
        const double noiseIc = 1.0 + dist(rng);                     // multiplier in [1-IcNoise, 1+IcNoise]
        dofHand->elemAuxF->setValue("NoisyIc", e, IndexType::Local, noiseIc*Ic);
    }
    dofHand->elemAuxF->UpdateGhosts();

    if(VerboseRank() and paramStr->getBoolParameter(Params::outputDebug)) {
        cout << "Number of elements: " << mesh->loc_nElem() << " / " << mesh->nElem() << endl;
        cout << "Number of nodes: " << mesh->loc_nPts() << " / " << mesh->nPts() << endl;
    }

    return dofHand;
}

double computeMeshQuality(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand)
{
    using namespace hiperlife;
    auto& mesh = *dofHand->mesh;

    // Mean-ratio shape quality of each element in the current (deformed) configuration:
    //   q = 4*sqrt(3) * A / (a^2 + b^2 + c^2)
    // q = 1 for an equilateral triangle, q -> 0 as the triangle degenerates.
    // Node coordinates are read from the mesh (_nodeData), which holds the deformed
    // positions after the converged step, so this measures deformed-element distortion.
    const double fourSqrt3 = 4.0 * std::sqrt(3.0);
    double minQuality{10};

    for (int e = 0; e < mesh.loc_nElem(); e++)
    {
        // Geometric corners only (mid-edge / control nodes are excluded for high-order bases).
        const std::vector<int> corners = mesh._connec->getNborList(e, IndexType::Local);

        double quality = 0.0;
        if (corners.size() == 3)
        {
            // getNborList returns Global node indices: the nodes of a local element may be ghosts.
            const double x0 = mesh.nodeCoord(corners[0], 'x', IndexType::Global);
            const double y0 = mesh.nodeCoord(corners[0], 'y', IndexType::Global);
            const double x1 = mesh.nodeCoord(corners[1], 'x', IndexType::Global);
            const double y1 = mesh.nodeCoord(corners[1], 'y', IndexType::Global);
            const double x2 = mesh.nodeCoord(corners[2], 'x', IndexType::Global);
            const double y2 = mesh.nodeCoord(corners[2], 'y', IndexType::Global);

            const double area = 0.5 * std::abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0));
            const double l2sum = (x1 - x0)*(x1 - x0) + (y1 - y0)*(y1 - y0)
                               + (x2 - x1)*(x2 - x1) + (y2 - y1)*(y2 - y1)
                               + (x0 - x2)*(x0 - x2) + (y0 - y2)*(y0 - y2);

            quality = (l2sum > 0.0) ? fourSqrt3 * area / l2sum : 0.0;
            minQuality = std::min(minQuality, quality);
        }

        dofHand->elemAuxF->setValue("MeshQuality", e, IndexType::Local, quality);
    }
    dofHand->elemAuxF->UpdateGhosts();
    MPI_Allreduce(MPI_IN_PLACE, &minQuality, 1, MPI_DOUBLE, MPI_MIN, dofHand->comm());
    return minQuality;
}

// Border-based instability diagnostics: helpers for analyzeSolution() at the end of this file.
namespace
{

struct BorderNode
{
    double xR{}, yR{};    ///< reference coordinates
    double xS{}, yS{};    ///< stretched (target) coordinates of the current load factor
    double x{},  y{};     ///< deformed coordinates
    double arcS{};        ///< arc-length parameter along the stretched border, used for ordering
    double r{};           ///< current radius, sqrt(x^2 + y^2)
};

struct BorderRings
{
    std::vector<BorderNode> inner;
    std::vector<BorderNode> outer;
};

struct InstabilityState
{
    double epsPrev{0.0};                            ///< border excess length of the previous step
    std::vector<std::array<double,3>> amplHistory;  ///< (stretch, relAmpl_RMS, relAmpl_peak) per step
    int onsetStep{-1};                              ///< step at which the onset fired, -1 until then
};

struct ThicknessProfile
{
    double minThk{std::numeric_limits<double>::max()};
    double maxThk{std::numeric_limits<double>::lowest()};
    double minTheta{0.0};
    double maxTheta{0.0};

    bool hasMin() const { return minThk != std::numeric_limits<double>::max(); }
    bool hasMax() const { return maxThk != std::numeric_limits<double>::lowest(); }
};

struct BorderMetrics
{
    double rMeanIn{}, rMeanOut{};        ///< mean deformed radius of each border
    double LsmoothIn{}, LsmoothOut{};    ///< length of each border projected on its own mean circle
    double epsIn{}, epsOut{}, epsMax{};  ///< excess length L_def/L_smooth - 1
    double amplIn{}, amplOut{};          ///< RMS radial deviation
    double relAmpl{}, relPeak{};         ///< RMS / peak deviation of the worse border, over r_mean
    int    modeIn{}, modeOut{};          ///< dominant Fourier mode (lobes around the ring)
    double lambdaIn{}, lambdaOut{};      ///< wavelength of the dominant mode
    bool   selfXInner{false}, selfXOuter{false};
};

BorderRings gatherBorderRings(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand)
{
    using namespace hiperlife;

    const MAxis innerAxis = MAxis::Xmin;
    const MAxis outerAxis = MAxis::Xmax;

    // Pack as a flat array of NFIELDS doubles per node for the MPI transfer:
    // border(0=inner,1=outer), xR, yR, xS, yS, x, y, arc_s, r_current
    constexpr int NFIELDS = 9;
    std::vector<double> localData;

    auto& mesh = *dofHand->mesh;
    for (int i = 0; i < mesh.loc_nPts(); i++) {
        const bool isInner = mesh.isNodeInMAxis(innerAxis, i, IndexType::Local);
        const bool isOuter = mesh.isNodeInMAxis(outerAxis, i, IndexType::Local);
        if (!isInner && !isOuter)
            continue;

        const double xR = dofHand->nodeAuxF->getValue("xR", i, IndexType::Local);
        const double yR = dofHand->nodeAuxF->getValue("yR", i, IndexType::Local);
        const double xS = dofHand->nodeAuxF->getValue("xS", i, IndexType::Local);
        const double yS = dofHand->nodeAuxF->getValue("yS", i, IndexType::Local);
        const double x  = mesh.nodeCoord(i, 'x', IndexType::Local);
        const double y  = mesh.nodeCoord(i, 'y', IndexType::Local);

        // Arc-length parameter along the stretched border for continuous ordering:
        // s = R_s * theta, where R_s = sqrt(xS²+yS²) and theta = atan2(yS,xS)
        const double arc_s = std::sqrt(xS * xS + yS * yS) * std::atan2(yS, xS);

        const double r_current = std::sqrt(x * x + y * y);
        const double border    = isInner ? 0.0 : 1.0;

        localData.insert(localData.end(), {border, xR, yR, xS, yS, x, y, arc_s, r_current});
    }

    // Gather all border data to rank 0
    int myCount = static_cast<int>(localData.size());
    int nRanks;
    MPI_Comm_size(dofHand->comm(), &nRanks);

    std::vector<int> counts(nRanks, 0);
    MPI_Gather(&myCount, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, dofHand->comm());

    std::vector<int> displs(nRanks, 0);
    int totalCount = 0;
    if (VerboseRank()) {
        for (int r = 0; r < nRanks; r++) {
            displs[r] = totalCount;
            totalCount += counts[r];
        }
    }

    std::vector<double> allData;
    if (VerboseRank())
        allData.resize(totalCount);

    MPI_Gatherv(localData.data(), myCount, MPI_DOUBLE,
                allData.data(), counts.data(), displs.data(), MPI_DOUBLE,
                0, dofHand->comm());

    BorderRings rings;
    if (VerboseRank()) {
        const int nNodes = totalCount / NFIELDS;
        for (int n = 0; n < nNodes; n++) {
            const int b = n * NFIELDS;
            const BorderNode node{allData[b+1], allData[b+2],    // xR, yR
                                  allData[b+3], allData[b+4],    // xS, yS
                                  allData[b+5], allData[b+6],    // x,  y
                                  allData[b+7],                  // arc_s
                                  allData[b+8]};                 // r_current
            if (static_cast<int>(allData[b]) == 0)
                rings.inner.push_back(node);
            else
                rings.outer.push_back(node);
        }
        const auto byArcS = [](const BorderNode& a, const BorderNode& b) { return a.arcS < b.arcS; };
        std::sort(rings.inner.begin(), rings.inner.end(), byArcS);
        std::sort(rings.outer.begin(), rings.outer.end(), byArcS);
    }
    return rings;
}

double meanStretchedRadius(const std::vector<BorderNode>& nodes)
{
    double sum = 0.0;
    for (const BorderNode& n : nodes)
        sum += std::sqrt(n.xS * n.xS + n.yS * n.yS);
    return nodes.empty() ? 0.0 : sum / static_cast<double>(nodes.size());
}

void writeBorderCsv(const std::string& fname, const std::vector<BorderNode>& nodes)
{
    double arcMin = std::numeric_limits<double>::max();
    double arcMax = std::numeric_limits<double>::lowest();
    for (const BorderNode& n : nodes) {
        arcMin = std::min(arcMin, n.arcS);
        arcMax = std::max(arcMax, n.arcS);
    }
    const double arcSpan = (arcMax > arcMin) ? (arcMax - arcMin) : 1.0;
    const double r_s     = meanStretchedRadius(nodes);

    std::ofstream file(fname);
    file << "#xR,yR,xS,yS,x,y,arc_s,arc_s_norm,r_current,delta_r\n" << std::setprecision(12);
    for (const BorderNode& n : nodes) {
        file << n.xR   << ","
             << n.yR   << ","
             << n.xS   << ","
             << n.yS   << ","
             << n.x    << ","
             << n.y    << ","
             << n.arcS << ","
             << (n.arcS - arcMin) / arcSpan << ","
             << n.r    << ","
             << n.r - r_s << "\n";
    }
}

double raySegmentDistance(double dx, double dy, double ax, double ay, double bx, double by)
{
    const double ex = bx - ax, ey = by - ay;
    const double det = ex * dy - dx * ey;
    if (std::abs(det) < 1e-14) return -1.0;           // ray parallel to segment
    const double t = (ex * ay - ax * ey) / det;       // distance along the ray
    const double u = (dx * ay - dy * ax) / det;       // position along the segment
    if (u < 0.0 || u > 1.0 || t < 0.0) return -1.0;
    return t;                                         // = radius, since (dx,dy) is a unit vector
}

// Returns -1 if the ray misses. innerPick takes the innermost crossing, otherwise the outermost.
double rayCastRadius(const std::vector<BorderNode>& poly, double theta, bool innerPick)
{
    const int m = static_cast<int>(poly.size());
    if (m < 2) return -1.0;
    const double dx = std::cos(theta), dy = std::sin(theta);
    double best = -1.0;
    bool found = false;
    for (int k = 0; k < m; k++) {
        const BorderNode& A = poly[k];
        const BorderNode& B = poly[(k + 1) % m];      // (k+1)%m closes the loop
        const double t = raySegmentDistance(dx, dy, A.x, A.y, B.x, B.y);
        if (t < 0.0) continue;
        if (!found) { best = t; found = true; }
        else best = innerPick ? std::min(best, t) : std::max(best, t);
    }
    return found ? best : -1.0;
}

ThicknessProfile writeThicknessCsv(const std::string& fname, const BorderRings& rings)
{
    // Assumes each border is star-shaped about the origin (one crossing per ray).
    constexpr int nTheta = 720;
    ThicknessProfile profile;

    std::ofstream tfile(fname);
    tfile << "#theta,r_inner,r_outer,thickness\n" << std::setprecision(12);
    for (int j = 0; j < nTheta; j++) {
        const double theta = -M_PI + (2.0 * M_PI * j) / nTheta;
        const double ri = rayCastRadius(rings.inner, theta, true);
        const double ro = rayCastRadius(rings.outer, theta, false);
        const double th = (ri >= 0.0 && ro >= 0.0) ? (ro - ri) : -1.0;
        tfile << theta << "," << ri << "," << ro << "," << th << "\n";
        if (th >= 0.0 && th < profile.minThk) { profile.minThk = th; profile.minTheta = theta; }
        if (th >= 0.0 && th > profile.maxThk) { profile.maxThk = th; profile.maxTheta = theta; }
    }
    return profile;
}

double closedDeformedLength(const std::vector<BorderNode>& nodes)
{
    const int m = static_cast<int>(nodes.size());
    double L = 0.0;
    for (int k = 0; k < m; k++) {
        const BorderNode& n0 = nodes[k];
        const BorderNode& n1 = nodes[(k + 1) % m];    // (k+1)%m closes the loop
        const double dx = n1.x - n0.x;
        const double dy = n1.y - n0.y;
        L += std::sqrt(dx * dx + dy * dy);
    }
    return L;
}

double meanDeformedRadius(const std::vector<BorderNode>& nodes)
{
    if (nodes.empty()) return 0.0;
    double s = 0.0;
    for (const BorderNode& n : nodes) s += n.r;
    return s / static_cast<double>(nodes.size());
}

double smoothLength(const std::vector<BorderNode>& nodes, double rMean)
{
    // Projected on the mean circle, not on xS: equilibrium sits at a different radius, which would
    // leave a spurious offset in eps.
    const int m = static_cast<int>(nodes.size());
    double L = 0.0;
    for (int k = 0; k < m; k++) {
        const BorderNode& n0 = nodes[k];
        const BorderNode& n1 = nodes[(k + 1) % m];
        const double t0 = std::atan2(n0.y, n0.x);     // deformed angle
        const double t1 = std::atan2(n1.y, n1.x);
        const double dx = rMean * (std::cos(t1) - std::cos(t0));
        const double dy = rMean * (std::sin(t1) - std::sin(t0));
        L += std::sqrt(dx * dx + dy * dy);
    }
    return L;
}

std::vector<double> deviationSignal(const std::vector<BorderNode>& nodes, double rMean)
{
    std::vector<double> d;
    d.reserve(nodes.size());
    for (const BorderNode& n : nodes)
        d.push_back(n.r - rMean);
    return d;
}

double rmsAmplitude(const std::vector<double>& d)
{
    const int N = static_cast<int>(d.size());
    if (N == 0) return 0.0;
    double mean = 0.0;
    for (double v : d) mean += v;
    mean /= N;
    double s2 = 0.0;
    for (double v : d) s2 += (v - mean) * (v - mean);
    return std::sqrt(s2 / N);
}

double peakAmplitude(const std::vector<double>& d)
{
    double m = 0.0;
    for (double v : d) m = std::max(m, std::abs(v));
    return m;
}

// {mode, amplitude} of the strongest lobe; the mean (k=0) is skipped. O(N^2) DFT, N is small.
std::pair<int,double> dominantMode(const std::vector<double>& d)
{
    const int N = static_cast<int>(d.size());
    if (N < 4) return {0, 0.0};
    int bestK = 0;
    double bestA = -1.0;
    for (int k = 1; k <= N / 2; k++) {
        double re = 0.0, im = 0.0;
        for (int j = 0; j < N; j++) {
            const double ang = 2.0 * M_PI * k * j / N;
            re += d[j] * std::cos(ang);
            im -= d[j] * std::sin(ang);
        }
        const double amp = 2.0 * std::sqrt(re * re + im * im) / N;
        if (amp > bestA) { bestA = amp; bestK = k; }
    }
    return {bestK, bestA};
}

bool selfIntersects(const std::vector<BorderNode>& nodes)
{
    const int m = static_cast<int>(nodes.size());
    if (m < 4) return false;
    auto X = [&](int k) { return nodes[k % m].x; };
    auto Y = [&](int k) { return nodes[k % m].y; };
    auto orient = [](double ax, double ay, double bx, double by, double cx, double cy) {
        return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
    };
    for (int i = 0; i < m; i++) {
        for (int j = i + 2; j < m; j++) {
            if (i == 0 && j == m - 1) continue;   // adjacent through the loop closure
            const double o1 = orient(X(i), Y(i), X(i+1), Y(i+1), X(j),   Y(j));
            const double o2 = orient(X(i), Y(i), X(i+1), Y(i+1), X(j+1), Y(j+1));
            const double o3 = orient(X(j), Y(j), X(j+1), Y(j+1), X(i),   Y(i));
            const double o4 = orient(X(j), Y(j), X(j+1), Y(j+1), X(i+1), Y(i+1));
            if (((o1 > 0) != (o2 > 0)) && ((o3 > 0) != (o4 > 0)))
                return true;
        }
    }
    return false;
}

BorderMetrics computeBorderMetrics(const BorderRings& rings)
{
    BorderMetrics m;

    m.rMeanIn  = meanDeformedRadius(rings.inner);
    m.rMeanOut = meanDeformedRadius(rings.outer);

    const std::vector<double> dIn  = deviationSignal(rings.inner,  m.rMeanIn);
    const std::vector<double> dOut = deviationSignal(rings.outer, m.rMeanOut);

    const double Ldef_in  = closedDeformedLength(rings.inner);
    const double Ldef_out = closedDeformedLength(rings.outer);
    m.LsmoothIn  = smoothLength(rings.inner,  m.rMeanIn);
    m.LsmoothOut = smoothLength(rings.outer, m.rMeanOut);
    m.epsIn  = (m.LsmoothIn  > 0.0) ? Ldef_in  / m.LsmoothIn  - 1.0 : 0.0;
    m.epsOut = (m.LsmoothOut > 0.0) ? Ldef_out / m.LsmoothOut - 1.0 : 0.0;
    // eps can go (meaninglessly) negative once the border folds and stops being star-shaped about
    // the origin; clamp so a collapsed baseline cannot later produce a spurious eps-ratio fire on
    // the rebound.
    m.epsMax = std::max({m.epsIn, m.epsOut, 0.0});

    m.amplIn  = rmsAmplitude(dIn);
    m.amplOut = rmsAmplitude(dOut);
    m.selfXInner = selfIntersects(rings.inner);
    m.selfXOuter = selfIntersects(rings.outer);

    // Relative undulation amplitude of the worse border. Unlike eps (quadratic in mode number, so
    // short-wavelength pre-buckling wrinkles dominate it), the RMS amplitude responds linearly to
    // the fold and jumps sharply at the onset.
    m.relAmpl = std::max(m.amplIn  / std::max(m.rMeanIn,  1e-12),
                         m.amplOut / std::max(m.rMeanOut, 1e-12));
    m.relPeak = std::max(peakAmplitude(dIn)  / std::max(m.rMeanIn,  1e-12),
                         peakAmplitude(dOut) / std::max(m.rMeanOut, 1e-12));

    // Spectrum every step (cheap), so the pre-onset mode content is visible when diagnosing runs;
    // the classification label is still only meaningful past the onset.
    m.modeIn  = dominantMode(dIn).first;
    m.modeOut = dominantMode(dOut).first;
    m.lambdaIn  = (m.modeIn  > 0) ? m.LsmoothIn  / m.modeIn  : 0.0;
    m.lambdaOut = (m.modeOut > 0) ? m.LsmoothOut / m.modeOut : 0.0;

    return m;
}

void updateBucklingOnset(const BorderMetrics& m,
                         const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr,
                         int step, InstabilityState& state)
{
    const double bucklingTol    = paramStr->getRealParameter(Params::bucklingTol);
    const double bucklingGrowth = paramStr->getRealParameter(Params::bucklingGrowth);
    const double stretchNow     = paramStr->getRealParameter(Params::stretchRatio);
    const double loadWindow     = 0.01;               // baseline lag, in stretch-ratio units
    const double amplFloor      = 10.0 * bucklingTol; // keeps early noise from tripping the ratio

    // Lagging the baseline by load rather than by step makes the onset fire at the same load
    // whatever the time step. Most recent step at least loadWindow away, in either direction.
    double rmsBase = -1.0, peakBase = -1.0;
    for (int k = static_cast<int>(state.amplHistory.size()) - 1; k >= 0; k--)
        if (std::abs(state.amplHistory[k][0] - stretchNow) >= loadWindow) {
            rmsBase  = state.amplHistory[k][1];
            peakBase = state.amplHistory[k][2];
            break;
        }
    auto jumps = [&](double value, double base) {
        return base >= 0.0 && value > amplFloor
            && value > bucklingGrowth * std::max(base, amplFloor);
    };
    const bool amplJump = jumps(m.relAmpl, rmsBase) || jumps(m.relPeak, peakBase);
    const bool epsJump  = (state.epsPrev > 0.0) && (m.epsMax > bucklingTol)
                       && (m.epsMax > bucklingGrowth * std::max(state.epsPrev, bucklingTol));
    const bool geomOnset = m.selfXInner || m.selfXOuter;

    if (state.onsetStep < 0 && (amplJump || epsJump || geomOnset)) {
        state.onsetStep = step;
        const char* trigger = jumps(m.relAmpl, rmsBase) ? "amplitude jump (RMS)"
                            : jumps(m.relPeak, peakBase) ? "amplitude jump (peak)"
                            : epsJump                    ? "eps jump"
                                                         : "border self-intersection (late backstop)";
        std::cout << ">>> BUCKLING ONSET at step " << step << " (" << trigger << ")" << std::endl;
    }
    state.epsPrev = m.epsMax;
    state.amplHistory.push_back({stretchNow, m.relAmpl, m.relPeak});
}

std::string classifyInstability(const BorderMetrics& m, bool buckled)
{
    if (!buckled) return "smooth";
    const double aMax = std::max(m.amplIn, m.amplOut);
    const double aMin = std::min(m.amplIn, m.amplOut);
    const double ampRatio = (aMax > 0.0) ? aMin / aMax : 0.0;
    return (ampRatio > 0.5 && m.modeIn == m.modeOut) ? "buckling" : "creasing";
}

void appendInstabilityRow(const std::string& fname, int step,
                          const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr,
                          const BorderMetrics& m, const std::string& classification,
                          double minQuality, const ThicknessProfile& thk)
{
    const double timeNow = paramStr->getRealParameter(Params::time);
    const double stretchRatio = paramStr->getRealParameter(Params::stretchRatio);

    std::ofstream ts(fname, (step == 0) ? std::ios::trunc : std::ios::app);
    if (step == 0)
        ts << "#step,time,stretch_ratio,rmean_inner,rmean_outer,eps_inner,eps_outer,"
              "ampl_inner,ampl_outer,mode_inner,mode_outer,lambda_inner,lambda_outer,class,"
              "min_quality,selfx_inner,selfx_outer,rel_peak,"
              "min_thickness,max_thickness\n";
    ts << std::setprecision(12)
       << step << "," << timeNow << "," << stretchRatio << ","
       << m.rMeanIn << "," << m.rMeanOut << ","
       << m.epsIn << "," << m.epsOut << ","
       << m.amplIn << "," << m.amplOut << ","
       << m.modeIn << "," << m.modeOut << ","
       << m.lambdaIn << "," << m.lambdaOut << ","
       << classification << ","
       << minQuality << ","
       << (m.selfXInner ? 1 : 0) << "," << (m.selfXOuter ? 1 : 0) << ","
       << m.relPeak << ","
       << (thk.hasMin() ? thk.minThk : -1.0) << ","
       << (thk.hasMax() ? thk.maxThk : -1.0) << "\n";
}

void printStepSummary(const hiperlife::SmartPtr<hiperlife::HiPerProblem>& hiperProbl,
                      double minQuality, const ThicknessProfile& thk)
{
    using namespace hiperlife;
    if (!VerboseRank()) return;

    std::cout << "Rayleighian: " << hiperProbl->globalIntegral("Rayleighian") << std::endl;
    std::cout << "J: " << hiperProbl->globalIntegral("J") << " Im2: " << hiperProbl->globalIntegral("Im2") << std::endl;
    std::cout << "MinTriangleQuality: " << minQuality << std::endl;
    if (thk.hasMin()) {
        std::cout << "MinThickness: " << thk.minThk << " (theta=" << thk.minTheta << ")"
                  << " MaxThickness: " << thk.maxThk << " (theta=" << thk.maxTheta << ")" << std::endl;
        std::cout << "Ratio Min/Max: " << thk.minThk / thk.maxThk << std::endl;
    }
}

void writeStepVtk(const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand,
                  const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr, int step)
{
    const std::string prefix = paramStr->getStringParameter(Params::prefix);
    const double time = paramStr->getRealParameter(Params::time);
    dofHand->printFileVtk(prefix + "_" + std::to_string(step), true, time, {}, {});
    dofHand->printFileVtk(prefix + "_last", true, time, {}, {});
}

} // namespace

int analyzeSolution(const hiperlife::SmartPtr<hiperlife::HiPerProblem>& hiperProbl,
                    const hiperlife::SmartPtr<hiperlife::DOFsHandler>& dofHand,
                    const hiperlife::SmartPtr<hiperlife::ParamStructure>& paramStr)
{
    using namespace hiperlife;
    hiperlife::timer::start("analysis");

    /// Diagnostics state carried across calls; only rank 0 updates it, and the onset step it holds
    /// is broadcast to every rank before returning.
    static InstabilityState state;

    const int step = paramStr->getIntParameter(Params::step);
    const std::string prefix = paramStr->getStringParameter(Params::prefix);
    const std::string suffix = "_" + std::to_string(step) + ".csv";

    /// Mesh diagnostics (both collective, so every rank must reach them)
    const double minQuality = computeMeshQuality(dofHand);

    /// Border diagnostics: gather is collective, everything downstream of it is rank 0 only
    const BorderRings rings = gatherBorderRings(dofHand);

    ThicknessProfile thk;
    if (VerboseRank())
    {
        writeBorderCsv(prefix + "_border_inner" + suffix, rings.inner);
        writeBorderCsv(prefix + "_border_outer" + suffix, rings.outer);
        thk = writeThicknessCsv(prefix + "_thickness" + suffix, rings);

        const BorderMetrics metrics = computeBorderMetrics(rings);
        updateBucklingOnset(metrics, paramStr, step, state);
        const std::string classification = classifyInstability(metrics, state.onsetStep >= 0);

        std::cout << "Instability: class=" << classification
                  << " eps(in,out)=" << metrics.epsIn << "," << metrics.epsOut
                  << " ampl(in,out)=" << metrics.amplIn << "," << metrics.amplOut
                  << " mode(in,out)=" << metrics.modeIn << "," << metrics.modeOut
                  << " lambda(in,out)=" << metrics.lambdaIn << "," << metrics.lambdaOut
                  << " selfX(in,out)=" << metrics.selfXInner << "," << metrics.selfXOuter << std::endl;

        appendInstabilityRow(prefix + "_instability.csv", step, paramStr,
                             metrics, classification, minQuality, thk);
    }

    /// Output
    if (step % paramStr->getIntParameter(Params::outEvery) == 0)
        writeStepVtk(dofHand, paramStr, step);
    printStepSummary(hiperProbl, minQuality, thk);
    if (step % paramStr->getIntParameter(Params::outEvery) == 0)
        timer::output();

    // Broadcast the onset step (decided on rank 0) so every rank returns the same value and can
    // take a collective stop/continue decision without deadlocking.
    int onsetStepOut = state.onsetStep;
    MPI_Bcast(&onsetStepOut, 1, MPI_INT, 0, dofHand->comm());

    hiperlife::timer::stop("analysis");
    return onsetStepOut;
}
