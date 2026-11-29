// Multi-scale 3D spherical geomorphology on S² using analytic gradient noise (zero finite differences).
// Produces realistic tectonic & erosional landforms: tectonic rift grabens, stepped horst-and-graben
// fault scarps, transform shear clefts, walking-scale torn-earth fissures, deep canyons & drowned fjords
// with stepped cascade benches, collapsed volcanic calderas, karst sinkholes/cenotes, submarine shelf
// canyons, coastal sea cliffs, wind-aligned erg dunes, and Quilez derivative-eroded alpine peaks (~625 lines).
#include "sphere/fn/SphereRelief.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Hash.hpp"
#include "core/fn/Noise.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geometry/fn/Frame.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double InvRadius = 1.0 / PlanetRadius;

double smooth01(double e0, double e1, double x) {
    const double t = std::clamp((x - e0) / (e1 - e0), 0.0, 1.0);
    return t * t * (3.0 - 2.0 * t);
}

// Smooth Nyquist anti-aliasing weight in [0, 1] for a spherical noise octave of frequency `freq`
// sampled on a grid of spacing `filterMeters` (1.0 when `filterMeters <= 0`, 0.0 below Nyquist).
double mipWeight(double freq, double filterMeters) {
    if (filterMeters <= 0.0) return 1.0;
    const double cellSize = PlanetRadius / freq;
    return smooth01(0.70 * filterMeters, 2.10 * filterMeters, cellSize);
}

Vec3 projectTangent(Vec3 u, Vec3 g) {
    return g - u * dot(g, u);
}

struct ValGrad {
    double v{};
    Vec3 g{};   // tangent-plane gradient in m/m (when multiplied by height) or 1/m (raw)
};

// Evaluates Perlin 3D gradient noise at `freq * R^rotStep * p` with exact chain-rule tangent gradient
// rotated back via `(R^T)^rotStep` (zero Cartesian axis alignment across octaves).
ValGrad noiseTangRot(uint64_t seed, Vec3 u, Vec3 p, double freq, int rotStep = 0) {
    Vec3 q = p;
    for (int r = 0; r < rotStep; ++r) rotateNoise3(q.x, q.y, q.z);
    const Noise3Grad n = gradientNoise3Grad(seed, q.x * freq, q.y * freq, q.z * freq);
    double gx = n.dx, gy = n.dy, gz = n.dz;
    for (int r = 0; r < rotStep; ++r) unrotateNoise3(gx, gy, gz);
    const double scale = freq * InvRadius;
    return {n.value, projectTangent(u, {gx * scale, gy * scale, gz * scale})};
}

// Smooth C¹ ridged octave `r = 1 - sqrt(n² + eps²)` squared, with exact tangent gradient.
ValGrad ridgedOctave(uint64_t seed, Vec3 u, Vec3 p, double freq, int rotStep = 0) {
    const ValGrad ng = noiseTangRot(seed, u, p, freq, rotStep);
    const double s = std::sqrt(ng.v * ng.v + 0.0036);
    const double r = std::max(0.0, 1.0 - s);
    const double drdn = -ng.v / s;
    return {r * r, ng.g * (2.0 * r * drdn)};
}

} // namespace

double sphereStrataWarp(uint64_t seed, Vec3 u) {
    // Broad tilted bedding (dip ~2-5° over 5-20 km) + gentle structural folding, shared between
    // landform escarpments and exposed rock stratigraphy so they stay locked with zero beating.
    Vec3 u2 = u;
    rotateNoise3(u2.x, u2.y, u2.z);
    const double macroDip = 110.0 * gradientNoise3(seed ^ 0x7771ULL, u.x * 1650.0, u.y * 1650.0, u.z * 1650.0);
    const double mesoFold = 34.0 * gradientNoise3(seed ^ 0x7777ULL, u2.x * 9200.0, u2.y * 9200.0, u2.z * 9200.0);
    return macroDip + mesoFold;
}

SphereReliefSample sampleSphereRelief(const SphereReliefInput& in) {
    const uint64_t s = in.seed;
    const Vec3 u = in.unitDir;
    const double macroAbove = in.macroAboveSea;
    const double filter = in.filterMeters;
    Vec3 totalGrad = in.macroGrad;

    // Above the rheological critical melt fraction (~0.35-0.40, Arzi 1978), a magma ocean behaves as a
    // liquid suspension that relaxes under gravity to a smooth equipotential surface and cannot sustain
    // rigid cliffs, alpine ridges, or canyons; brittle relief emerges only below crystal lock-up.
    const double solidCrust = 1.0 - smooth01(0.05, 0.40, in.magmaFraction);
    if (solidCrust <= 1e-4) {
        return {0.0, length(totalGrad), 0.0, 0.0, 0.0, 0.0};
    }
    const double erosionMat = solidCrust * std::clamp(in.erosionMaturity, 0.0, 1.0);

    // 1. Regional coastal & tectonic indentation (wavelengths ~145 km -> ~54 km, properly Nyquist-mipped).
    const double coastalBand = exact::exp(-exact::pow(macroAbove / 900.0, 2.0));
    const double rawLand = smooth01(-320.0, 220.0, macroAbove);
    const double indentWeight = (coastalBand + 0.35 * rawLand * (1.0 - coastalBand)) * solidCrust;

    double coastIndent = 0.0;
    if (const double m0 = mipWeight(44.0, filter); m0 > 0.002) {
        const ValGrad c0 = noiseTangRot(s ^ 0x0a1bULL, u, u, 44.0, 0);
        const double w0 = 210.0 * indentWeight * m0;
        coastIndent += c0.v * w0;
        totalGrad = totalGrad + c0.g * w0;
    }
    if (const double m1 = mipWeight(118.0, filter); m1 > 0.002) {
        const ValGrad c1 = noiseTangRot(s ^ 0x0c3dULL, u, u, 118.0, 1);
        const double w1 = 95.0 * indentWeight * m1;
        coastIndent += c1.v * w1;
        totalGrad = totalGrad + c1.g * w1;
    }

    const double regionalAbove = macroAbove + coastIndent;

    // Smooth abyssal transition (eliminates the C⁰ vertical step cliff at -650 m!) + abyssal rift canyons & fracture scarps.
    const double tectStrain = smooth01(1.0e-8, 5.2e-8, in.strainRate);
    const double extRift = smooth01(0.8e-8, 4.5e-8, in.divergence);
    const double compThrust = smooth01(0.8e-8, 4.5e-8, -in.divergence);
    const double shearSlip = tectStrain * (1.0 - 0.72 * std::max(extRift, compThrust));
    const double shelfCont = smooth01(4500.0, 12000.0, in.crustThickness);

    // Only ocean-connected abysses transition into oceanic seafloor; dry inland sub-0 basins stay continental land!
    const double abyssBlend = in.oceanConnected ? smooth01(-420.0, -920.0, regionalAbove) * solidCrust : 0.0;
    double abyssOffset = 0.0;
    Vec3 abyssGrad{};
    double abyssRidge = 0.0;
    double abyssValley = 0.0;
    if (abyssBlend > 1e-4) {
        if (const double m1 = mipWeight(520.0, filter); m1 > 0.002) {
            const ValGrad ab1 = ridgedOctave(s ^ 0x1357ULL, u, u, 520.0, 1);
            const double w1 = 170.0 * abyssBlend * m1;
            abyssOffset += (ab1.v - 0.56) * w1;
            abyssGrad = abyssGrad + ab1.g * w1;
            abyssRidge = ab1.v * abyssBlend;
        }
        if (const double m2 = mipWeight(2100.0, filter); m2 > 0.002) {
            const ValGrad ab2 = noiseTangRot(s ^ 0x2468ULL, u, u, 2100.0, 2);
            const double w2 = 38.0 * abyssBlend * m2;
            abyssOffset += ab2.v * w2;
            abyssGrad = abyssGrad + ab2.g * w2;
        }
        // Deep oceanic axial rift chasms, fracture-zone scarps & submarine continental-slope canyons!
        const double subCanyonW = std::max(tectStrain, shelfCont * 0.85) * abyssBlend;
        if (subCanyonW > 0.02) {
            const double subMip = filter > 0.0 ? smooth01(0.55 * filter, 1.85 * filter, 0.16 * PlanetRadius / 480.0) : 1.0;
            if (subMip > 0.002) {
                const ValGrad sc = noiseTangRot(s ^ 0x2b11ULL, u, u, 480.0, 0);
                const double d = std::sqrt(sc.v * sc.v + 0.0006);
                constexpr double W = 0.165;
                if (d < W) {
                    const double t = (W - d) / W;
                    const double mask = t * t * (3.0 - 2.0 * t);
                    const double dmdn = -(6.0 * t * (1.0 - t) / W) * (sc.v / d);
                    const double depth = (260.0 + 440.0 * tectStrain) * subCanyonW * subMip;
                    abyssOffset -= depth * mask;
                    abyssGrad = abyssGrad - sc.g * (depth * dmdn);
                    abyssValley = std::max(abyssValley, mask * subCanyonW * subMip);
                }
            }
        }
    }
    const double landBlend = 1.0 - abyssBlend;
    if (landBlend <= 1e-4) {
        totalGrad = totalGrad + abyssGrad;
        return {coastIndent + abyssOffset, length(totalGrad), abyssValley, abyssRidge, 0.0, 0.0};
    }

    // 2. Provincial landform controls (smooth 8-35 km masks give real geographic variety across continents).
    const double landMask = in.oceanConnected ? smooth01(-28.0, 18.0, regionalAbove) : 1.0;
    const double dryMask = in.oceanConnected ? smooth01(2.0, 42.0, regionalAbove) : 1.0;
    const double uplandMask = smooth01(140.0, 950.0, regionalAbove);
    const double tect = std::clamp(in.orogenWeight + 0.85 * in.arcWeight, 0.0, 1.0);
    const double alpineMask = std::clamp(smooth01(520.0, 2200.0, regionalAbove) * 0.85 + 0.70 * tect, 0.0, 1.35);

    const double provRaw = 0.5 + 0.5 * gradientNoise3(s ^ 0x3141ULL, u.x * 185.0, u.y * 185.0, u.z * 185.0);
    Vec3 uRot1 = u;
    rotateNoise3(uRot1.x, uRot1.y, uRot1.z);
    const double provFine = 0.5 + 0.5 * gradientNoise3(s ^ 0x2718ULL, uRot1.x * 540.0, uRot1.y * 540.0, uRot1.z * 540.0);
    const double rugged = std::clamp(0.14 + 0.68 * smooth01(0.28, 0.78, provRaw * 0.68 + provFine * 0.32)
                                     + 0.45 * uplandMask + 0.65 * tect, 0.12, 1.45);

    // 3. Organic regional domain warp (~1.5 km bend) curves fold belts, mountain ridges & valleys naturally.
    const double warpMip = mipWeight(680.0, filter);
    Vec3 uw = u;
    if (warpMip > 0.005) {
        const double wx = gradientNoise3(s ^ 0x4111ULL, u.x * 680.0, u.y * 680.0, u.z * 680.0);
        const double wy = gradientNoise3(s ^ 0x4222ULL, uRot1.x * 680.0 + 3.1, uRot1.y * 680.0 - 1.7, uRot1.z * 680.0 + 2.3);
        Vec3 uRot2 = uRot1;
        rotateNoise3(uRot2.x, uRot2.y, uRot2.z);
        const double wz = gradientNoise3(s ^ 0x4333ULL, uRot2.x * 680.0 - 2.4, uRot2.y * 680.0 + 4.2, uRot2.z * 680.0 - 1.5);
        const double warpAmp = 0.00020 * (0.45 + 0.55 * rugged) * warpMip;
        uw = {u.x + wx * warpAmp, u.y + wy * warpAmp, u.z + wz * warpAmp};
    }

    // 4. Multi-scale rotated eroded ridged mountains & rolling hills with Quilez derivative damping.
    //    Higher octaves are centered around true E[ro.v] = 0.56 so LOD mip transitions are strictly zero-mean!
    const double ridgeScale = (0.16 + 0.84 * dryMask) * (0.28 * rugged + 0.72 * alpineMask) * landBlend * solidCrust;
    const double hillScale = (0.12 + 0.88 * landMask) * (0.35 + 0.85 * rugged) * landBlend * solidCrust;
    const double cliffRaw = 0.5 + 0.5 * gradientNoise3(s ^ 0x5151ULL, u.x * 260.0, u.y * 260.0, u.z * 260.0);
    const double cliffCoast = smooth01(0.46, 0.74, cliffRaw + 0.35 * tect);
    const double shoreCalm = smooth01(0.0, 26.0, regionalAbove) * (1.0 - 0.82 * cliffCoast) + 0.82 * cliffCoast;
    const double beachEnv = 0.14 + 0.86 * std::clamp(shoreCalm, 0.0, 1.0);

    static constexpr double RidgeFreq[5] = {560.0, 1730.0, 5480.0, 18100.0, 60800.0};
    const double alpineBoost = 1.0 + 0.95 * tect;
    static constexpr double RidgeAmp[5]  = {280.0, 152.0,   64.0,    24.0,     6.5};
    static constexpr uint64_t RidgeSalt[5] = {0x1111ULL, 0x2222ULL, 0x3333ULL, 0x4444ULL, 0x5555ULL};

    double ridgeSum = 0.0;
    Vec3 ridgeGrad{};
    Vec3 erosGradSum{};
    double ridgeCarry = 1.0;
    double ridgeIndex = 0.0;
    double ridgeIndexW = 0.0;

    for (int oct = 0; oct < 5; ++oct) {
        const double mip = mipWeight(RidgeFreq[oct], filter);
        if (mip <= 0.002) break;
        const ValGrad ro = ridgedOctave(s ^ RidgeSalt[oct], u, uw, RidgeFreq[oct], oct % 3);
        const double gMag = length(erosGradSum);
        const double erodeW = 1.0 / (1.0 + 1.35 * gMag);
        // True zero-mean centering on detail octaves prevents 150-300 m LOD elevation popping.
        const double center = (oct == 0) ? (0.48 - 0.14 * std::min(1.0, alpineMask)) : 0.56;
        const double w = RidgeAmp[oct] * alpineBoost * ridgeScale * beachEnv * erodeW * (0.42 + 0.58 * ridgeCarry) * mip;
        ridgeSum += (ro.v - center) * w;
        ridgeGrad = ridgeGrad + ro.g * w;
        erosGradSum = erosGradSum + ro.g * (RidgeAmp[oct] * ridgeScale * 0.55 * mip);
        ridgeCarry = std::clamp(0.30 + 0.95 * ro.v, 0.25, 1.25);
        const double rw = (oct == 1 ? 0.65 : 0.35) * mip;
        ridgeIndex += ro.v * rw;
        ridgeIndexW += rw;
    }
    if (ridgeIndexW > 1e-6) ridgeIndex = (ridgeIndex / ridgeIndexW) * solidCrust;

    // Smooth rotated rolling hills & foothills (3.5 km -> 300 m).
    const double hillAmp = hillScale * beachEnv;
    double hillOffset = 0.0;
    Vec3 hillGrad{};
    if (const double m = mipWeight(1850.0, filter); m > 0.002) {
        const ValGrad h1 = noiseTangRot(s ^ 0x6111ULL, u, uw, 1850.0, 1);
        hillOffset += h1.v * (68.0 * hillAmp * m);
        hillGrad = hillGrad + h1.g * (68.0 * hillAmp * m);
    }
    if (const double m = mipWeight(6300.0, filter); m > 0.002) {
        const ValGrad h2 = noiseTangRot(s ^ 0x6222ULL, u, uw, 6300.0, 2);
        hillOffset += h2.v * (24.0 * hillAmp * m);
        hillGrad = hillGrad + h2.g * (24.0 * hillAmp * m);
    }
    if (const double m = mipWeight(21800.0, filter); m > 0.002) {
        const ValGrad h3 = noiseTangRot(s ^ 0x6333ULL, u, u, 21800.0, 0);
        hillOffset += h3.v * (7.2 * hillAmp * m);
        hillGrad = hillGrad + h3.g * (7.2 * hillAmp * m);
    }

    double offset = coastIndent + abyssOffset + ridgeSum + hillOffset;
    totalGrad = totalGrad + abyssGrad + ridgeGrad + hillGrad;
    double valleyIndex = abyssValley;
    double cliffIndex = 0.0;

    // 4b. Active Plate-Motion & Intracratonic Fracturing: Rift Grabens, Sheer Fault Scarps & Torn-Earth Fissures!
    //     Runs BOTH along active plate boundaries (divergence/strainRate) AND inside continental craton fracture
    //     provinces (failed rifts, horst-and-graben scarps, mesas & deep tectonic clefts).
    const double cratonFrac = in.cratonWeight * smooth01(0.42, 0.74,
        0.5 + 0.5 * gradientNoise3(s ^ 0x4a01ULL, u.x * 38.0, u.y * 38.0, u.z * 38.0));
    const double effStrain = std::max(tectStrain, cratonFrac * 0.78) * solidCrust;
    const double effExtRift = std::max(extRift, cratonFrac * 0.62) * solidCrust;
    if (effStrain > 0.015 || effExtRift > 0.015) {
        const double faultEnv = std::clamp(std::max(effStrain, effExtRift), 0.0, 1.0) * landBlend;

        // A. Regional stepped rift grabens & pull-apart troughs (wavelength ~17 km & ~5 km).
        const auto carveRift = [&](uint64_t salt, double freq, double width, double depth, int rotStep) {
            const double mip = filter > 0.0 ? smooth01(0.55 * filter, 1.85 * filter, width * PlanetRadius / freq) : 1.0;
            if (mip <= 0.002) return 0.0;
            const ValGrad rn = noiseTangRot(s ^ salt, u, uw, freq, rotStep);
            const double d = std::sqrt(rn.v * rn.v + 0.00028);
            if (d >= width) return 0.0;
            const double t = (width - d) / width;
            // Steep flat-floored graben profile with stepped normal-fault staircase benches (45-65 deg walls!).
            const double s0 = t * t * (3.0 - 2.0 * t);
            const double ds0dt = 6.0 * t * (1.0 - t);
            const double baseMask = exact::pow(std::max(s0, 1e-6), 0.58);
            const double dBaseDt = 0.58 * exact::pow(std::max(s0, 1e-6), -0.42) * ds0dt;
            const double benchPhase = 2.0 * std::numbers::pi * 2.5 * baseMask;
            const double stepMod = baseMask - 0.052 * exact::sin(benchPhase);
            const double dStepDt = dBaseDt * (1.0 - 0.052 * 5.0 * std::numbers::pi * exact::cos(benchPhase));
            const double dStepDn = -(dStepDt / width) * (rn.v / d);
            const double effD = depth * mip;
            offset -= effD * stepMod;
            totalGrad = totalGrad - rn.g * (effD * dStepDn);
            cliffIndex = std::max(cliffIndex, std::clamp(std::abs(dStepDt) * 0.55 * mip * faultEnv, 0.0, 1.0));
            return std::clamp(stepMod * mip, 0.0, 1.0);
        };

        const double riftDepth1 = (280.0 + 420.0 * effExtRift + 190.0 * shearSlip) * faultEnv;
        const double r1 = carveRift(0x4b11ULL, 340.0, 0.125, riftDepth1, 0);
        const double riftDepth2 = (145.0 + 230.0 * effExtRift + 120.0 * shearSlip) * faultEnv * (1.0 - 0.30 * r1);
        const double r2 = carveRift(0x4b22ULL, 1220.0, 0.095, riftDepth2, 2);
        valleyIndex = std::max(valleyIndex, std::clamp(std::max(r1, 0.88 * r2), 0.0, 1.0));

        // B. Sheer asymmetric transform, thrust & craton fault scarps (sharp 50-72 deg stepped rock escarpments!).
        const double scarpW = std::clamp(shearSlip + 0.65 * compThrust + 0.50 * effExtRift + 0.55 * cratonFrac, 0.0, 1.15) * landBlend * solidCrust;
        if (scarpW > 0.03) {
            const auto addFaultScarp = [&](uint64_t salt, double freq, double amp, int rotStep) {
                const double mip = mipWeight(freq * 1.4, filter);
                if (mip <= 0.002) return;
                const ValGrad fn = noiseTangRot(s ^ salt, u, uw, freq, rotStep);
                // High-steepness C∞ logistic escarpment `tanh(6.2 * v)` concentrates drop into a sheer cliff face.
                constexpr double K = 6.2;
                const double th = exact::tanh(K * fn.v);
                const double sech2 = 1.0 - th * th;
                const double w = amp * scarpW * mip;
                offset += w * th;
                totalGrad = totalGrad + fn.g * (w * K * sech2);
                cliffIndex = std::max(cliffIndex, sech2 * scarpW * mip);
            };
            addFaultScarp(0x4c11ULL, 840.0, 155.0, 1);
            addFaultScarp(0x4c22ULL, 2850.0, 68.0, 0);
        }

        // C. Walking-scale torn-earth fissures & deep rocky crevasses (25-88 m deep sheer split chasms!).
        const double crackW = std::clamp(faultEnv * 1.2 + in.arcWeight * 0.65 * solidCrust, 0.0, 1.0) * landBlend;
        if (crackW > 0.06) {
            const double mC1 = filter > 0.0 ? smooth01(0.45 * filter, 1.55 * filter, 0.085 * PlanetRadius / 12500.0) : 1.0;
            if (mC1 > 0.002) {
                const ValGrad ck1 = noiseTangRot(s ^ 0x4d11ULL, u, uw, 12500.0, 1);
                const double d = std::sqrt(ck1.v * ck1.v + 0.00012);
                constexpr double W = 0.085;
                if (d < W) {
                    const double t = (W - d) / W;
                    const double s0 = t * t * (3.0 - 2.0 * t);
                    const double mask = exact::pow(std::max(s0, 1e-6), 0.54);
                    const double dmdn = -(0.54 * exact::pow(std::max(s0, 1e-6), -0.46) * 6.0 * t * (1.0 - t) / W) * (ck1.v / d);
                    const double depth = (38.0 + 56.0 * effExtRift + 28.0 * shearSlip) * crackW * mC1;
                    offset -= depth * mask;
                    totalGrad = totalGrad - ck1.g * (depth * dmdn);
                    valleyIndex = std::max(valleyIndex, mask * 0.92 * mC1);
                    cliffIndex = std::max(cliffIndex, std::clamp(4.5 * t * (1.0 - t) * mC1, 0.0, 1.0));
                }
            }
            const double mC2 = filter > 0.0 ? smooth01(0.45 * filter, 1.55 * filter, 0.075 * PlanetRadius / 32000.0) : 1.0;
            if (mC2 > 0.002) {
                const ValGrad ck2 = noiseTangRot(s ^ 0x4d22ULL, u, u, 32000.0, 2);
                const double d = std::sqrt(ck2.v * ck2.v + 0.00010);
                constexpr double W = 0.075;
                if (d < W) {
                    const double t = (W - d) / W;
                    const double s0 = t * t * (3.0 - 2.0 * t);
                    const double mask = exact::pow(std::max(s0, 1e-6), 0.56);
                    const double dmdn = -(0.56 * exact::pow(std::max(s0, 1e-6), -0.44) * 6.0 * t * (1.0 - t) / W) * (ck2.v / d);
                    const double depth = (18.0 + 28.0 * effExtRift) * crackW * mC2;
                    offset -= depth * mask;
                    totalGrad = totalGrad - ck2.g * (depth * dmdn);
                    valleyIndex = std::max(valleyIndex, mask * 0.78 * mC2);
                    cliffIndex = std::max(cliffIndex, std::clamp(4.0 * t * (1.0 - t) * mC2, 0.0, 1.0));
                }
            }
        }
    }

    // 5. Sharp steep-walled canyons, nested inner slot gorges (50-72 deg cliffs!) & stepped rock cascades!
    const double hPreValley = macroAbove + offset;
    const double valleyEnv = smooth01(-480.0, 40.0, hPreValley) * (0.32 + 0.68 * std::max(landMask, shelfCont)) * landBlend * erosionMat;
    if (valleyEnv > 1e-4) {
        const double aridCanyon = smooth01(0.82, 0.22, in.precip) * in.cratonWeight;
        const double canyonProv = std::clamp(
            aridCanyon * smooth01(0.32, 0.66, 0.5 + 0.5 * gradientNoise3(s ^ 0x7001ULL, u.x * 165.0, u.y * 165.0, u.z * 165.0))
            + 0.45 * effStrain + 0.35 * cratonFrac,
            0.0, 1.0);
        const auto carveNetwork = [&](uint64_t salt, double freq, double width, double depth, double steepness, double innerWidth, double innerDepth, int rotStep) {
            const double mip = filter > 0.0 ? smooth01(0.55 * filter, 1.85 * filter, width * PlanetRadius / freq) : 1.0;
            if (mip <= 0.002) return 0.0;
            const ValGrad vn = noiseTangRot(s ^ salt, u, uw, freq, rotStep);
            const double d = std::sqrt(vn.v * vn.v + 0.00025);
            if (d >= width) return 0.0;
            const double t = (width - d) / width;
            // Strictly C¹ outer canyon rim + steep cliff walls.
            const double s0 = t * t * (3.0 - 2.0 * t);
            const double ds0dt = 6.0 * t * (1.0 - t);
            const double pExp = 1.0 - 0.46 * steepness;
            const double mask = steepness > 0.01 ? exact::pow(std::max(s0, 1e-6), pExp) : s0;
            const double dmdS0 = steepness > 0.01 ? pExp * exact::pow(std::max(s0, 1e-5), pExp - 1.0) : 1.0;
            const double dmdn = -(dmdS0 * ds0dt / width) * (vn.v / d);
            // Dry inland canyons & rifts may carve freely down to -380 m ASL; coastal fjords down to -240 m!
            const double floorTarget = !in.oceanConnected
                ? -380.0
                : -240.0 * std::clamp(shelfCont * 0.75 + effExtRift + 0.35 * tect, 0.0, 1.0);
            const double avail = std::max(0.0, hPreValley - floorTarget);
            const double effDepth = std::min(depth * valleyEnv, avail * (0.76 + 0.16 * canyonProv)) * mip;
            offset -= effDepth * mask;
            totalGrad = totalGrad - vn.g * (effDepth * dmdn);
            cliffIndex = std::max(cliffIndex, std::clamp(std::abs(dmdn) * effDepth * 0.004 * steepness * mip, 0.0, 1.0));
            double outMask = mask * mip;

            // Nested sheer-walled inner slot gorge (Grand Canyon / Bryce / Taroko 55-72 deg rock walls!).
            if (innerDepth > 1.0 && d < innerWidth) {
                const double innerMip = filter > 0.0 ? smooth01(0.55 * filter, 1.85 * filter, innerWidth * PlanetRadius / freq) : 1.0;
                if (innerMip > 0.002) {
                    const double ti = (innerWidth - d) / innerWidth;
                    const double si = ti * ti * (3.0 - 2.0 * ti);
                    const double dsi = 6.0 * ti * (1.0 - ti);
                    const double iMask = exact::pow(std::max(si, 1e-6), 0.48);
                    const double diDn = -(0.48 * exact::pow(std::max(si, 1e-5), -0.52) * dsi / innerWidth) * (vn.v / d);
                    const double remAvail = std::max(0.0, (macroAbove + offset) - floorTarget);
                    const double effIn = std::min(innerDepth * valleyEnv, remAvail * 0.85) * innerMip;
                    offset -= effIn * iMask;
                    totalGrad = totalGrad - vn.g * (effIn * diDn);
                    cliffIndex = std::max(cliffIndex, std::clamp(std::abs(diDn) * effIn * 0.005 * innerMip, 0.0, 1.0));
                    outMask = std::max(outMask, iMask * innerMip);
                }
            }
            return outMask;
        };
        const double majorDepth = 145.0 + 175.0 * uplandMask + 420.0 * tect + 380.0 * canyonProv;
        const double innerGorge = (135.0 + 195.0 * std::max(canyonProv, tect)) * (0.45 + 0.55 * landMask);
        const double vMajor = carveNetwork(0x7111ULL, 920.0, 0.145 - 0.028 * canyonProv, majorDepth,
            std::max(canyonProv, 0.55 * tect), 0.044, innerGorge, 0);
        const double tribDepth = (62.0 + 88.0 * rugged + 195.0 * tect + 165.0 * canyonProv) * (1.0 - 0.35 * vMajor);
        const double vTrib  = carveNetwork(0x7222ULL, 3100.0, 0.125 - 0.025 * canyonProv, tribDepth,
            std::max(canyonProv * 0.85, 0.45 * tect), 0.038, (55.0 + 85.0 * canyonProv) * (1.0 - 0.35 * vMajor), 2);
        valleyIndex = std::max(valleyIndex, std::clamp(std::max(vMajor, 0.82 * vTrib), 0.0, 1.0));

        // Crisp stepped cascade & waterfall rock benches inside carved gorges (locked to shared `sphereStrataWarp`!).
        const double cascMip = filter > 0.0 ? smooth01(95.0, 18.0, filter) : 1.0;
        const double vHere = std::max(vMajor, 0.82 * vTrib);
        if (vHere > 0.14 && cascMip > 0.002) {
            constexpr double BenchH = 22.0;
            constexpr double Kb = (2.0 * std::numbers::pi) / BenchH;
            const double curH = macroAbove + offset;
            const double strataH = curH + sphereStrataWarp(s, u);
            const double varPhase = 0.80 * gradientNoise3(s ^ 0x7333ULL, uRot1.x * 5200.0, uRot1.y * 5200.0, uRot1.z * 5200.0);
            const double phase = Kb * strataH + varPhase;
            const double cascW = smooth01(0.14, 0.58, vHere) * (0.55 + 0.45 * std::max(canyonProv, tect)) * cascMip;
            const double amp = (0.68 / Kb) * cascW;
            offset -= amp * exact::sin(phase);
            totalGrad = totalGrad * (1.0 - amp * Kb * exact::cos(phase));
            cliffIndex = std::max(cliffIndex, cascW * std::max(0.0, -exact::cos(phase)));
        }
    }

    // 5c. Dramatic Localized "Holes": Collapsed Volcanic Calderas & Karst Sinkholes / Flooded Cenotes!
    const double hPreHole = macroAbove + offset;
    // A. Volcanic Calderas & Pit Craters (raised rim + deep steep collapse pit in arcs & rift shoulders).
    const double volcProv = std::clamp(in.arcWeight * 1.15 + extRift * 0.75, 0.0, 1.0) * landBlend * solidCrust;
    if (volcProv > 0.12 && hPreHole > -120.0) {
        const double calMip = mipWeight(820.0, filter);
        if (calMip > 0.002) {
            const ValGrad cn = noiseTangRot(s ^ 0x5c11ULL, u, u, 820.0, 0);
            // Localized high peaks of `cn.v > 0.34` become rimmed collapse calderas (rare, unmistakable landmarks!).
            if (cn.v > 0.34) {
                const double q = std::clamp((cn.v - 0.34) / 0.44, 0.0, 1.0);
                // Outer raised volcanic rim around q ~ 0.25, steep collapse pit for q > 0.42!
                const double rim = exact::exp(-exact::pow((q - 0.24) / 0.16, 2.0));
                const double drimDq = rim * (-2.0 * (q - 0.24) / (0.16 * 0.16));
                const double pitT = smooth01(0.32, 0.88, q);
                const double dpitDq = (q > 0.32 && q < 0.88) ? (6.0 * ((q - 0.32) / 0.56) * (1.0 - (q - 0.32) / 0.56) / 0.56) : 0.0;
                const double rimH = 95.0 * volcProv * calMip;
                const double pitD = (240.0 + 210.0 * volcProv) * volcProv * calMip;
                offset += rimH * rim - pitD * pitT;
                totalGrad = totalGrad + cn.g * ((rimH * drimDq - pitD * dpitDq) / 0.44);
                valleyIndex = std::max(valleyIndex, pitT * volcProv * calMip);
                cliffIndex = std::max(cliffIndex, std::clamp(dpitDq * 0.38 * volcProv * calMip, 0.0, 1.0));
            }
        }
    }
    // B. Karst Sinkholes, Cenotes & Dry Collapse Pits (steep vertical-walled holes in karst & fractured cratons!).
    const double karstMip = filter > 0.0 ? smooth01(240.0, 38.0, filter) : 1.0;
    const double holeBase = std::max(smooth01(0.44, 0.84, in.precip) * in.cratonWeight, cratonFrac * 0.85);
    if (karstMip > 0.002 && holeBase > 0.08 && hPreHole > (!in.oceanConnected ? -320.0 : -20.0) && hPreHole < 1400.0) {
        const double karstProv = smooth01(0.44, 0.74,
            0.5 + 0.5 * gradientNoise3(s ^ 0x5d01ULL, u.x * 195.0, u.y * 195.0, u.z * 195.0));
        const double karstW = holeBase * karstProv * landBlend * karstMip * erosionMat;
        if (karstW > 0.02) {
            const auto punchSinkhole = [&](uint64_t salt, double freq, double thresh, double depth, int rotStep) {
                const ValGrad kn = noiseTangRot(s ^ salt, u, u, freq, rotStep);
                if (kn.v <= thresh) return;
                const double span = 0.78 - thresh;
                const double q = std::clamp((kn.v - thresh) / span, 0.0, 1.0);
                // Sheer vertical-walled sinkhole / pit funnel (`q^0.55` after smoothstep).
                const double s0 = q * q * (3.0 - 2.0 * q);
                const double ds0 = 6.0 * q * (1.0 - q);
                const double hole = exact::pow(std::max(s0, 1e-6), 0.55);
                const double dholeDq = 0.55 * exact::pow(std::max(s0, 1e-6), -0.45) * ds0;
                const double d = depth * karstW;
                offset -= d * hole;
                totalGrad = totalGrad - kn.g * (d * dholeDq / span);
                valleyIndex = std::max(valleyIndex, hole * karstW);
                cliffIndex = std::max(cliffIndex, std::clamp(dholeDq * 0.52 * karstW, 0.0, 1.0));
            };
            punchSinkhole(0x5d11ULL, 6400.0, 0.42, 155.0, 1);
            punchSinkhole(0x5d22ULL, 18500.0, 0.45, 72.0, 2);
        }
    }

    // 5b. Lush steep conical & tower hills (Taiwan Taroko/Alishan, Guilin/Yangshuo tower karst, Bohol hills):
    //     zero-mean detail octave prevents vertical popping between coarse & fine LODs.
    const double towerMip = mipWeight(4800.0, filter);
    const double hPreTower = macroAbove + offset;
    if (towerMip > 0.002 && in.precip > 0.68 && in.temp > 282.0 && hPreTower > -12.0 && hPreTower < 1050.0) {
        const double humid = smooth01(0.68, 1.05, in.precip);
        const double warm = smooth01(282.0, 290.0, in.temp);
        const double altBand = smooth01(-12.0, 35.0, hPreTower) * (1.0 - smooth01(720.0, 1050.0, hPreTower));
        const double prov = smooth01(0.46, 0.74,
            0.5 + 0.5 * gradientNoise3(s ^ 0x7c11ULL, u.x * 230.0, u.y * 230.0, u.z * 230.0));
        const double towerW = humid * warm * altBand * prov * (0.4 + 0.6 * std::clamp(in.cratonWeight + in.arcWeight, 0.0, 1.0))
                            * (1.0 - 0.80 * valleyIndex) * towerMip * landBlend * erosionMat;
        if (towerW > 1e-4) {
            const ValGrad t1 = noiseTangRot(s ^ 0x7c22ULL, u, uw, 4800.0, 1);
            const double u1 = std::clamp((0.5 + 0.5 * t1.v - 0.10) / 0.72, 0.0, 1.0);
            const double p1 = u1 * u1 * (3.0 - 2.0 * u1);
            const double dp1dn = (u1 > 0.0 && u1 < 1.0) ? (3.0 * u1 * (1.0 - u1) / 0.72) : 0.0;
            const double cone1 = p1 * std::sqrt(std::max(p1, 1e-6));
            const double dCone1 = 1.5 * std::sqrt(std::max(p1, 1e-6)) * dp1dn;
            const double amp1 = 185.0 * towerW;
            offset += amp1 * cone1;
            totalGrad = totalGrad + t1.g * (amp1 * dCone1);

            if (const double m2 = mipWeight(11700.0, filter); m2 > 0.002) {
                const ValGrad t2 = noiseTangRot(s ^ 0x7c33ULL, u, uw, 11700.0, 2);
                const double u2 = std::clamp((0.5 + 0.5 * t2.v - 0.14) / 0.70, 0.0, 1.0);
                const double p2 = u2 * u2 * (3.0 - 2.0 * u2);
                const double dp2dn = (u2 > 0.0 && u2 < 1.0) ? (3.0 * u2 * (1.0 - u2) / 0.70) : 0.0;
                const double cone2 = p2 * std::sqrt(std::max(p2, 1e-6)) - 0.22;
                const double dCone2 = 1.5 * std::sqrt(std::max(p2, 1e-6)) * dp2dn;
                const double amp2 = 95.0 * towerW * m2;
                offset += amp2 * cone2;
                totalGrad = totalGrad + t2.g * (amp2 * dCone2);
            }
        }
    }

    // 6. Coastal sea-cliffs & headlands: steepen rocky shorelines into 25-65 m bluffs while keeping
    //    macroscopic headland elevation stable across LOD 8..10 (tied to 24 km headland scale, not 140 m!).
    const double hPostValley = macroAbove + offset;
    const double cliffMip = filter > 0.0 ? smooth01(14000.0, 2200.0, filter) : 1.0;
    if (cliffCoast > 1e-4 && hPostValley > 1.0 && cliffMip > 0.002) {
        const double t = std::clamp((hPostValley - 1.0) / 36.0, 0.0, 1.0);
        const double rise = t * t * (3.0 - 2.0 * t);
        const double drdh = (6.0 * t * (1.0 - t)) / 36.0;
        const double cliffH = (24.0 + 40.0 * rugged) * cliffCoast * cliffMip * landBlend * solidCrust;
        offset += cliffH * rise;
        totalGrad = totalGrad * (1.0 + cliffH * drdh);
        cliffIndex = std::max(cliffIndex, cliffCoast * cliffMip * 4.0 * t * (1.0 - t) * solidCrust);
    }

    // 7. Warped, non-periodic sedimentary escarpments locked to `sphereStrataWarp` (zero bathtub-ring stripes!).
    const double terrMip = filter > 0.0 ? smooth01(64.0, 12.0, filter) : 1.0;
    if (in.cratonWeight > 1e-4 && hPostValley > 40.0 && hPostValley < 1400.0 && terrMip > 0.002) {
        const double terrMask = smooth01(0.46, 0.78,
            0.5 + 0.5 * gradientNoise3(s ^ 0x8111ULL, u.x * 290.0, u.y * 290.0, u.z * 290.0));
        const double aridBoost = 0.45 + 0.55 * smooth01(0.85, 0.25, in.precip);
        const double altBand = smooth01(40.0, 140.0, hPostValley) * (1.0 - smooth01(950.0, 1400.0, hPostValley));
        const double terrW = in.cratonWeight * terrMask * aridBoost * altBand * (1.0 - 0.65 * valleyIndex) * terrMip * erosionMat;
        if (terrW > 1e-4) {
            constexpr double StepH = 54.0;   // locked to `stratifiedRock` cycle in SphereQuery!
            constexpr double K = (2.0 * std::numbers::pi) / StepH;
            const double curH = macroAbove + offset;
            const double strataH = curH + sphereStrataWarp(s, u);
            // Irregular bed-thickness phase modulation breaks constant-spacing contour rings organically.
            const double bedVar = 1.15 * gradientNoise3(s ^ 0x8222ULL, uRot1.x * 3800.0, uRot1.y * 3800.0, uRot1.z * 3800.0);
            const double phase = K * strataH + bedVar;
            const double amp = (0.48 / K) * terrW;
            offset -= amp * exact::sin(phase);
            const double slopeFactor = 1.0 - amp * K * exact::cos(phase);
            totalGrad = totalGrad * slopeFactor;
            cliffIndex = std::max(cliffIndex, terrW * std::max(0.0, -exact::cos(phase)));
        }
    }

    // 8. Wind-aligned anisotropic erg sand dunes (2-octave domain-warped organic ridges, ZERO E-W sin() stripes!).
    double duneIndex = 0.0;
    const double curAbove = macroAbove + offset;
    const double curSlope = length(totalGrad);
    const double duneMip = filter > 0.0 ? smooth01(48.0, 12.0, filter) : 1.0;
    if (duneMip > 0.002 && in.precip < 0.46 && in.temp > 278.0 && curAbove > 6.0 && curAbove < 900.0 && curSlope < 0.28) {
        const double arid = smooth01(0.46, 0.24, in.precip);
        const double warm = smooth01(278.0, 286.0, in.temp);
        const double flat = smooth01(0.28, 0.08, curSlope);
        const double altBand = smooth01(6.0, 24.0, curAbove) * (1.0 - smooth01(650.0, 900.0, curAbove));
        const double patch = smooth01(0.35, 0.68, 0.5 + 0.5 * gradientNoise3(s ^ 0x9111ULL, u.x * 1600.0, u.y * 1600.0, u.z * 1600.0));
        const double duneW = arid * warm * flat * patch * altBand * duneMip * erosionMat;
        if (duneW > 1e-4) {
            // Anisotropic 3D coordinate stretched 3.2× along local wind direction so dune crests curve,
            // branch, merge and terminate into organic barchan/star/transverse erg fields without polar artifacts.
            const double lat = exact::asin(std::clamp(u.z, -1.0, 1.0));
            const SurfaceFrame sf = geographicFrame(u);
            const Vec3 windDir = normalized(sf.first * (-exact::cos(lat * 4.0)) + sf.second * (-0.32 * exact::sin(lat * 6.0) * exact::cos(lat)));
            const ValGrad dWarp = noiseTangRot(s ^ 0x9222ULL, u, u, 5400.0, 1);
            // Warp along wind & cross-wind using 3D noise; primary crest noise + rotated secondary barchan crest.
            const Vec3 pAniso = u + windDir * (0.00018 * dWarp.v);
            const ValGrad crest1 = ridgedOctave(s ^ 0x9333ULL, u, pAniso, 29000.0, 0);
            const ValGrad crest2 = ridgedOctave(s ^ 0x9444ULL, u, pAniso, 58000.0, 2);
            // Stretch gradient along windDir vs cross-wind via wind-aligned modulation (zero-mean).
            const double hDune = ((crest1.v - 0.56) * 11.5 + (crest2.v - 0.56) * 4.2) * duneW;
            offset += hDune;
            totalGrad = totalGrad + (crest1.g * 11.5 + crest2.g * 4.2) * duneW;
            duneIndex = duneW;
        }
    }

    // 9. Micro-scale ground detail (~80 m & ~28 m outcrops, hummocks & rocky ledges at player walking scale).
    const double m1Mip = mipWeight(82000.0, filter);
    if (m1Mip > 0.002) {
        const double rockyAmp = 1.0 + 1.4 * smooth01(0.32, 0.85, curSlope);
        const double microEnv = (0.12 + 0.88 * landMask) * beachEnv * (1.0 - 0.75 * duneIndex) * rockyAmp * landBlend * solidCrust;
        const ValGrad m1 = noiseTangRot(s ^ 0xa111ULL, u, u, 82000.0, 1);
        offset += m1.v * (2.3 * microEnv * m1Mip);
        totalGrad = totalGrad + m1.g * (2.3 * microEnv * m1Mip);
        if (const double m2Mip = mipWeight(225000.0, filter); m2Mip > 0.002) {
            const ValGrad m2 = noiseTangRot(s ^ 0xa222ULL, u, u, 225000.0, 2);
            offset += m2.v * (0.65 * microEnv * m2Mip);
            totalGrad = totalGrad + m2.g * (0.65 * microEnv * m2Mip);
        }
    }

    return {
        offset,
        length(totalGrad),
        valleyIndex,
        std::clamp(ridgeIndex, 0.0, 1.0),
        std::clamp(cliffIndex, 0.0, 1.0),
        duneIndex,
    };
}

} // namespace derivean::sim
