// Cohesive adiabatic decompression melting tables (dry and hydrous to 10 GPa, ~3.4 MB float storage)
// with unimodal hydrous solidus peak search and shared column integration (572 lines).
#include "sphere/fn/MantleMelting.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/RootFind.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/ArcPetrology.hpp"
#include "petrology/fn/MagmaticWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace derivean::sim {
namespace {

// Katz et al. (2003), Table 3 and Herzberg et al. (2000) / Hirschmann (2000) high-pressure
// peridotite continuation to 10 GPa (~309 km), credits/planet.md.
constexpr double MaximumPressure = 10.0e9;
constexpr double PressurePerMetre = mantle::MantleDensity * physics::Gravity;
constexpr double MaximumDepth = MaximumPressure / PressurePerMetre;

// Katz et al. (2003), Eq. 23 and Table 2.
constexpr double Adiabat = 40.0e-6 / (mantle::MantleDensity * mantle::SilicateHeatCapacity);
constexpr double EntropyRatio = 300.0 / mantle::SilicateHeatCapacity;

// Compact L3-resident float tables (~0.53 MB dry + ~3.0 MB hydrous across slices 1..24).
constexpr int DryPotentialSegments = 256;
constexpr int DryDepthSegments = 64;
constexpr int HydrousWaterSlices = 24;
constexpr int HydrousPotentialSegments = 128;
constexpr int HydrousDepthSegments = 32;
constexpr double MaxTabulatedWater = 0.005;

struct MeltMoment {
    double mass{};
    double thermal{};
    double water{};
    double carbon{};
};

struct MeltMomentF {
    float mass{};
    float thermal{};
    float water{};
    float carbon{};
};

struct MeltIntegralF {
    MeltMomentF uniform;
    MeltMomentF depth;
};

struct ColumnEvaluation {
    double depth{};
    double meltColumn{};
    double thermalColumn{};
    double waterColumn{};
    double carbonColumn{};
    double sourceFluxDepth{};
};

template <int DepthSegs>
struct TabulatedColumn {
    float onsetDepthM{};
    std::array<MeltIntegralF, DepthSegs + 1> integrals{};
};

template <int DepthSegs>
struct MeltingSlice {
    double solidusPotentialK{};
    double liquidusPotentialK{};
    std::vector<TabulatedColumn<DepthSegs>> columns;
};

template <int DepthSegs>
constexpr double ascentAt(int index) {
    const double share = double(index) / DepthSegs;
    return share * share;
}

inline MeltMoment toDouble(const MeltMomentF& m) {
    return {double(m.mass), double(m.thermal), double(m.water), double(m.carbon)};
}

inline MeltMomentF toFloat(const MeltMoment& m) {
    return {float(m.mass), float(m.thermal), float(m.water), float(m.carbon)};
}

double thermalMoment(double meltFraction) {
    return -core::exact::expm1(-EntropyRatio * meltFraction) / EntropyRatio;
}

MeltMoment momentForMelt(double meltFraction) {
    if (!(meltFraction > 0.0)) return {};
    return {meltFraction, thermalMoment(meltFraction),
            petrology::batchMeltWaterFraction(meltFraction), batchMeltCarbonFraction(meltFraction)};
}

MeltMoment blendMoments(const MeltMoment& low, const MeltMoment& high, double fraction) {
    return {std::lerp(low.mass, high.mass, fraction), std::lerp(low.thermal, high.thermal, fraction),
            std::lerp(low.water, high.water, fraction), std::lerp(low.carbon, high.carbon, fraction)};
}

MeltMoment integrateMoment(const MeltMoment& prefix, const MeltMoment& previous, const MeltMoment& next, double span) {
    const double half = 0.5 * span;
    return {prefix.mass + (previous.mass + next.mass) * half,
            prefix.thermal + (previous.thermal + next.thermal) * half,
            prefix.water + (previous.water + next.water) * half,
            prefix.carbon + (previous.carbon + next.carbon) * half};
}

ColumnEvaluation blendEvaluations(const ColumnEvaluation& low, const ColumnEvaluation& high, double fraction) {
    const double depth = std::lerp(low.depth, high.depth, fraction);
    if (depth <= 0.0) return {};
    return {depth,
            std::lerp(low.meltColumn, high.meltColumn, fraction),
            std::lerp(low.thermalColumn, high.thermalColumn, fraction),
            std::lerp(low.waterColumn, high.waterColumn, fraction),
            std::lerp(low.carbonColumn, high.carbonColumn, fraction),
            std::lerp(low.sourceFluxDepth, high.sourceFluxDepth, fraction)};
}

DecompressionMelting toDecompressionMelting(const ColumnEvaluation& eval, double potentialK) {
    if (eval.depth <= 0.0 || eval.meltColumn <= 0.0) return {};
    const double meltPotential = potentialK * (eval.thermalColumn / eval.meltColumn);
    return {eval.depth, eval.meltColumn, meltPotential, eval.waterColumn, eval.carbonColumn, eval.sourceFluxDepth};
}

template <int DepthSegs>
std::pair<MeltMoment, MeltMoment> integralAt(const TabulatedColumn<DepthSegs>& column, double q, bool depthWeighted) {
    const int d = std::min(int(std::sqrt(q) * DepthSegs), DepthSegs - 1);
    const double low = ascentAt<DepthSegs>(d);
    const double fraction = std::clamp((q - low) / (ascentAt<DepthSegs>(d + 1) - low), 0.0, 1.0);
    const auto& prefix = column.integrals[size_t(d)];
    const MeltMoment prefU = toDouble(prefix.uniform);
    const MeltMoment uniform = blendMoments(prefU, toDouble(column.integrals[size_t(d + 1)].uniform), fraction);
    const MeltMoment depth = depthWeighted ? integrateMoment(toDouble(prefix.depth), prefU, uniform, q - low) : MeltMoment{};
    return {uniform, depth};
}

template <int DepthSegs>
double columnMassOnlyAt(const TabulatedColumn<DepthSegs>& column, double lidM) {
    const double onsetM = double(column.onsetDepthM);
    const double depth = onsetM - std::max(0.0, lidM);
    if (depth <= 0.0 || onsetM <= 0.0) return 0.0;
    const double q = depth / onsetM;
    const int d = std::min(int(std::sqrt(q) * DepthSegs), DepthSegs - 1);
    const double low = ascentAt<DepthSegs>(d);
    const double fraction = std::clamp((q - low) / (ascentAt<DepthSegs>(d + 1) - low), 0.0, 1.0);
    const double mass = std::lerp(double(column.integrals[size_t(d)].uniform.mass),
                                  double(column.integrals[size_t(d + 1)].uniform.mass), fraction);
    return std::min(depth, onsetM * mass);
}

template <int DepthSegs>
ColumnEvaluation columnMeltAt(const TabulatedColumn<DepthSegs>& column, double lidM, double buoyantShare) {
    const double onsetM = double(column.onsetDepthM);
    const double depth = onsetM - std::max(0.0, lidM);
    if (depth <= 0.0 || onsetM <= 0.0) return {};
    const double q = depth / onsetM;
    const auto [uniform, depthMoment] = integralAt(column, q, buoyantShare > 0.0);
    MeltMoment moments = uniform;
    if (buoyantShare > 0.0) {
        const double relativeShearDepth = petrology::AsthenosphereShearDepthM / onsetM;
        const double cappedQ = std::max(0.0, q - relativeShearDepth);
        const MeltMoment below = cappedQ > 0.0 ? integralAt(column, cappedQ, true).second : MeltMoment{};
        const MeltMoment buoyant{(depthMoment.mass - below.mass) / relativeShearDepth,
                                 (depthMoment.thermal - below.thermal) / relativeShearDepth,
                                 (depthMoment.water - below.water) / relativeShearDepth,
                                 (depthMoment.carbon - below.carbon) / relativeShearDepth};
        moments = blendMoments(uniform, buoyant, buoyantShare);
    }
    const double meltColumn = std::min(depth, onsetM * moments.mass);
    const double thermalColumn = std::min(depth, onsetM * moments.thermal);
    const double waterColumn = std::min(depth, onsetM * moments.water);
    const double carbonColumn = std::min(depth, onsetM * moments.carbon);
    const double shearedDepth = std::min(depth, petrology::AsthenosphereShearDepthM);
    const double buoyantFluxDepth = depth - shearedDepth + 0.5 * shearedDepth * (shearedDepth / petrology::AsthenosphereShearDepthM);
    const double sourceFluxDepth = std::lerp(depth, buoyantFluxDepth, buoyantShare);
    return {depth, meltColumn, thermalColumn, waterColumn, carbonColumn, sourceFluxDepth};
}

template <int DepthSegs>
ColumnEvaluation evaluateSlice(const MeltingSlice<DepthSegs>& slice, int potentialSegs,
                               double potentialK, double lidM, double buoyantShare) {
    if (potentialK <= slice.solidusPotentialK) return {};
    const double tempShare = std::min(1.0, (potentialK - slice.solidusPotentialK)
                                         / (slice.liquidusPotentialK - slice.solidusPotentialK));
    const double index = tempShare * potentialSegs;
    const int t = std::min(int(index), potentialSegs - 1);
    const double fraction = index - t;
    return blendEvaluations(columnMeltAt(slice.columns[size_t(t)], lidM, buoyantShare),
                            columnMeltAt(slice.columns[size_t(t + 1)], lidM, buoyantShare), fraction);
}

template <int DepthSegs, typename OnsetFn, typename MeltFn>
void populateSlice(MeltingSlice<DepthSegs>& slice, int potentialSegs, OnsetFn&& onsetFn, MeltFn&& meltFn) {
    slice.columns.resize(size_t(potentialSegs) + 1);
    for (int t = 1; t < potentialSegs; ++t) {
        const double potential = std::lerp(slice.solidusPotentialK, slice.liquidusPotentialK,
                                           double(t) / potentialSegs);
        const double onset = onsetFn(potential);
        auto& col = slice.columns[size_t(t)];
        col.onsetDepthM = float(onset / PressurePerMetre);
        if (onset <= 0.0) continue;
        MeltMoment previous = onset == MaximumPressure ? meltFn(potential, onset) : MeltMoment{};
        MeltMoment accUniform{}, accDepth{};
        for (int d = 1; d <= DepthSegs; ++d) {
            const double q = ascentAt<DepthSegs>(d);
            const auto current = meltFn(potential, onset * (1.0 - q));
            const double span = q - ascentAt<DepthSegs>(d - 1);
            const auto uniform = integrateMoment(accUniform, previous, current, span);
            const auto depth = integrateMoment(accDepth, accUniform, uniform, span);
            col.integrals[size_t(d)] = {toFloat(uniform), toFloat(depth)};
            accUniform = uniform;
            accDepth = depth;
            previous = current;
        }
    }
    auto& full = slice.columns.back();
    full.onsetDepthM = float(MaximumDepth);
    const double moltenThermal = thermalMoment(1.0);
    for (int d = 1; d <= DepthSegs; ++d) {
        const double q = ascentAt<DepthSegs>(d);
        const double first = 0.5 * q * q;
        full.integrals[size_t(d)] = {
            toFloat({q, q * moltenThermal, q, q}),
            toFloat({first, first * moltenThermal, first, first})
        };
    }
}

double dryOnsetPressure(double potentialK) {
    const auto solidusPotential = [](double pressure) {
        return petrology::dryPeridotiteCurve(pressure).solidus * core::exact::exp(-Adiabat * pressure);
    };
    static const double baseSolidus = solidusPotential(MaximumPressure);
    if (potentialK >= baseSolidus) return MaximumPressure;
    double low = 0.0, high = MaximumPressure;
    for (int i = 0; i < 32; ++i) {
        const double middle = std::midpoint(low, high);
        if (potentialK > solidusPotential(middle)) low = middle;
        else high = middle;
    }
    return std::midpoint(low, high);
}

MeltMoment dryAdiabaticMelt(double potentialK, double pressure) {
    const auto curve = petrology::dryPeridotiteCurve(pressure);
    const double unmeltedK = potentialK * core::exact::exp(Adiabat * pressure);
    if (unmeltedK <= curve.solidus) return {};
    static const double fullMeltCooling = core::exact::exp(-EntropyRatio);
    static const double fullThermalMoment = thermalMoment(1.0);
    if (unmeltedK * fullMeltCooling >= curve.liquidus) return {1.0, fullThermalMoment, 1.0, 1.0};
    double low = 0.0, high = petrology::equilibriumPeridotiteMeltFraction(curve, unmeltedK);
    for (int i = 0; i < 22; ++i) {
        const double middle = std::midpoint(low, high);
        const double cooledK = unmeltedK * core::exact::exp(-EntropyRatio * middle);
        if (petrology::equilibriumPeridotiteMeltFraction(curve, cooledK) > middle) low = middle;
        else high = middle;
    }
    return momentForMelt(std::midpoint(low, high));
}

const MeltingSlice<DryDepthSegments>& dryMeltingSlice() {
    static const MeltingSlice<DryDepthSegments> slice = [] {
        const double liquidusPotential = petrology::dryPeridotiteCurve(MaximumPressure).liquidus *
                                         core::exact::exp(EntropyRatio - Adiabat * MaximumPressure);
        MeltingSlice<DryDepthSegments> result{petrology::dryPeridotiteCurve(0.0).solidus, liquidusPotential, {}};
        populateSlice(result, DryPotentialSegments, dryOnsetPressure, dryAdiabaticMelt);
        return result;
    }();
    return slice;
}

double hydrousSolidusPotentialK(double pressurePa, double bulkWaterReq) {
    const double w0 = std::min(petrology::hydrousPeridotiteWaterSatWtPercent(pressurePa), bulkWaterReq);
    const double shift = petrology::hydrousPeridotiteSolidusShiftK(w0);
    return (petrology::dryPeridotiteCurve(pressurePa).solidus - shift) * core::exact::exp(-Adiabat * pressurePa);
}

// Golden-section minimization of the strictly unimodal hydrous solidus potential temperature
// T_sol_pot(P) on [0, 3.5 GPa] finds exact (pStar, minSolidusK) for a water slice in 36 evals.
std::pair<double, double> findHydrousSolidusMinimum(double bulkWaterReq) {
    if (!(bulkWaterReq > 0.0)) return {0.0, petrology::dryPeridotiteCurve(0.0).solidus};
    // Saturation crossover P_sat where sat(P) == bulkWaterReq bounds the dip tightly.
    double lo = 0.0, hi = 3.5e9;
    constexpr double InvPhi = 0.6180339887498948482;
    double x1 = hi - InvPhi * (hi - lo);
    double x2 = lo + InvPhi * (hi - lo);
    double f1 = hydrousSolidusPotentialK(x1, bulkWaterReq);
    double f2 = hydrousSolidusPotentialK(x2, bulkWaterReq);
    for (int it = 0; it < 42; ++it) {
        if (f1 < f2) {
            hi = x2;
            x2 = x1; f2 = f1;
            x1 = hi - InvPhi * (hi - lo);
            f1 = hydrousSolidusPotentialK(x1, bulkWaterReq);
        } else {
            lo = x1;
            x1 = x2; f1 = f2;
            x2 = lo + InvPhi * (hi - lo);
            f2 = hydrousSolidusPotentialK(x2, bulkWaterReq);
        }
    }
    const double pStar = std::midpoint(lo, hi);
    return {pStar, hydrousSolidusPotentialK(pStar, bulkWaterReq)};
}

// Given the unimodal minimum pStar, T_sol_pot(P) is strictly increasing on [pStar, MaximumPressure],
// so a single 22-step bisection locates the exact onset pressure even < 0.1 K above solidus.
double bisectHydrousOnset(double potentialK, double pStart, double bulkWaterReq) {
    if (potentialK >= hydrousSolidusPotentialK(MaximumPressure, bulkWaterReq)) return MaximumPressure;
    if (potentialK <= hydrousSolidusPotentialK(pStart, bulkWaterReq)) return 0.0;
    double lo = pStart, hi = MaximumPressure;
    for (int i = 0; i < 22; ++i) {
        const double mid = std::midpoint(lo, hi);
        if (potentialK > hydrousSolidusPotentialK(mid, bulkWaterReq)) lo = mid;
        else hi = mid;
    }
    return std::midpoint(lo, hi);
}

double hydrousMeltAt(double potentialK, double pressurePa, double waterMassFraction) {
    const auto curve = petrology::dryPeridotiteCurve(pressurePa);
    const double unmeltedK = potentialK * core::exact::exp(Adiabat * pressurePa);
    const double bulkWtPercent = 100.0 * std::min(1.0, waterMassFraction);
    const double saturation = petrology::hydrousPeridotiteWaterSatWtPercent(pressurePa);
    const double w0 = std::min(saturation, bulkWtPercent / petrology::PeridotiteWaterPartition);
    const double maxShift = petrology::hydrousPeridotiteSolidusShiftK(w0);
    if (unmeltedK + maxShift <= curve.solidus) return 0.0;
    const auto residual = [&](double f) {
        const double water = std::min(saturation, bulkWtPercent / (petrology::PeridotiteWaterPartition + (1.0 - petrology::PeridotiteWaterPartition) * f));
        const double shift = petrology::hydrousPeridotiteSolidusShiftK(water);
        return petrology::equilibriumPeridotiteMeltFraction(curve, unmeltedK * core::exact::exp(-EntropyRatio * f) + shift) - f;
    };
    const double hi = petrology::equilibriumPeridotiteMeltFraction(curve, unmeltedK + maxShift);
    return core::illinoisRoot(0.0, hi, hi, residual(hi), residual, 24, 1.0e-5);
}

DecompressionMelting hydrousDecompressionMelting(double potentialK, double lidM, double share, double waterMassFraction) {
    const double clampedLidM = std::max(0.0, lidM);
    const double lidPressure = clampedLidM * PressurePerMetre;
    const double bulkWaterReq = 100.0 * std::min(1.0, waterMassFraction) / 0.01;
    const auto [pStar, minSolidus] = findHydrousSolidusMinimum(bulkWaterReq);
    if (potentialK <= minSolidus) return {};
    const double onsetPressurePa = bisectHydrousOnset(potentialK, std::max(lidPressure, pStar), bulkWaterReq);
    const double depth = onsetPressurePa / PressurePerMetre - clampedLidM;
    if (depth <= 0.0) return {};

    constexpr std::array<double, 8> glX{
        -0.960289856497536231684, -0.796666477413626739592, -0.525532409916328985818, -0.183434642495649804939,
         0.183434642495649804939,  0.525532409916328985818,  0.796666477413626739592,  0.960289856497536231684
    };
    constexpr std::array<double, 8> glW{
        0.101228536290376259153, 0.222381034453374470544, 0.313706645877887287338, 0.362683783378361982965,
        0.362683783378361982965, 0.313706645877887287338, 0.222381034453374470544, 0.101228536290376259153
    };
    double meltCol = 0.0, thermCol = 0.0, waterCol = 0.0, carbonCol = 0.0, fluxDepth = 0.0;
    const double halfDepth = 0.5 * depth;
    const double midDepth = clampedLidM + halfDepth;
    for (size_t q = 0; q < glX.size(); ++q) {
        const double z = midDepth + halfDepth * glX[q];
        const double weight = halfDepth * glW[q] * std::lerp(1.0, std::min(1.0, (z - clampedLidM) / petrology::AsthenosphereShearDepthM), share);
        const auto m = momentForMelt(hydrousMeltAt(potentialK, z * PressurePerMetre, waterMassFraction));
        meltCol += weight * m.mass;
        thermCol += weight * m.thermal;
        waterCol += weight * m.water;
        carbonCol += weight * m.carbon;
        fluxDepth += weight;
    }
    return toDecompressionMelting({depth, std::min(depth, meltCol), thermCol,
                                   std::min(depth, waterCol), std::min(depth, carbonCol), fluxDepth}, potentialK);
}

struct HydrousMeltingGrid {
    // Slices 1..HydrousWaterSlices are stored here; slice 0 routes directly to dryMeltingSlice().
    std::array<MeltingSlice<HydrousDepthSegments>, HydrousWaterSlices> slices;
};

const HydrousMeltingGrid& hydrousMeltingGrid() {
    static const HydrousMeltingGrid grid = [] {
        HydrousMeltingGrid result;
        const double liquidusPotential = petrology::dryPeridotiteCurve(MaximumPressure).liquidus
            * core::exact::exp(EntropyRatio - Adiabat * MaximumPressure);
        for (int s = 1; s <= HydrousWaterSlices; ++s) {
            const double u = double(s) / HydrousWaterSlices;
            const double water = MaxTabulatedWater * u * u;
            const double bulkWaterReq = 100.0 * std::min(1.0, water) / 0.01;
            const auto [pStar, minSolidus] = findHydrousSolidusMinimum(bulkWaterReq);
            auto& slice = result.slices[size_t(s - 1)];
            slice.solidusPotentialK = minSolidus;
            slice.liquidusPotentialK = liquidusPotential;
            populateSlice(slice, HydrousPotentialSegments,
                [pStar, bulkWaterReq](double potential) { return bisectHydrousOnset(potential, pStar, bulkWaterReq); },
                [water](double potential, double pressure) { return momentForMelt(hydrousMeltAt(potential, pressure, water)); });
        }
        return result;
    }();
    return grid;
}

ColumnEvaluation evaluateWaterSlice(int sliceIdx, double potentialK, double lidM, double share) {
    if (sliceIdx == 0)
        return evaluateSlice(dryMeltingSlice(), DryPotentialSegments, potentialK, lidM, share);
    return evaluateSlice(hydrousMeltingGrid().slices[size_t(sliceIdx - 1)], HydrousPotentialSegments, potentialK, lidM, share);
}

} // namespace

MantleWaterSliceLookup prepareMantleWaterLookup(double waterMassFraction) {
    if (!(waterMassFraction > 0.0) || !std::isfinite(waterMassFraction))
        return {0.0, 0, 0, 0.0, true, true};
    if (waterMassFraction > MaxTabulatedWater)
        return {waterMassFraction, 0, 0, 0.0, false, false};
    const double u = std::sqrt(waterMassFraction / MaxTabulatedWater) * HydrousWaterSlices;
    const int lowIdx = std::min(int(u), HydrousWaterSlices - 1);
    return {waterMassFraction, lowIdx, lowIdx + 1, u - double(lowIdx), false, true};
}

DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare,
                                          const MantleWaterSliceLookup& water, double basaltFraction) {
    if (!(potentialK > 0.0) || !(basaltFraction > 0.0) || !std::isfinite(potentialK) || !std::isfinite(lidM) ||
        !std::isfinite(buoyantShare) || !std::isfinite(basaltFraction) || lidM >= MaximumDepth)
        return {};
    const double share = std::clamp(buoyantShare, 0.0, 1.0);
    // Nielsen & Hopper (2004): depletion raises the solidus by 440 D / (1 - D),
    // while sensible heat uses the actual unshifted source potential temperature.
    // Xie & Tackley (2004): scale remaining fertility smoothly to zero as extractable
    // basalt is exhausted (preserving hot Archean komatiitic melting for fertile pyrolite).
    const double lookupK = potentialK - petrology::peridotiteDepletionShiftK(basaltFraction);
    if (!(lookupK > 0.0)) return {};
    const double capacity = std::min(1.0, basaltFraction / petrology::PrimordialBasaltFraction);
    const auto capAndFinish = [&](ColumnEvaluation eval) {
        const double maxMelt = capacity * eval.sourceFluxDepth;
        if (eval.meltColumn > maxMelt && eval.meltColumn > 0.0) {
            const double scale = maxMelt / eval.meltColumn;
            eval.meltColumn = maxMelt;
            eval.thermalColumn *= scale;
            eval.waterColumn *= scale;
            eval.carbonColumn *= scale;
        }
        return toDecompressionMelting(eval, potentialK);
    };
    if (water.useDry)
        return capAndFinish(evaluateSlice(dryMeltingSlice(), DryPotentialSegments, lookupK, lidM, share));
    if (!water.tabulated) {
        auto result = hydrousDecompressionMelting(lookupK, lidM, share, water.waterMassFraction);
        const double maxMelt = capacity * result.sourceFluxDepthM;
        if (result.meltColumnM > maxMelt && result.meltColumnM > 0.0) {
            const double scale = maxMelt / result.meltColumnM;
            result.meltColumnM = maxMelt;
            result.waterEquivalentColumnM *= scale;
            result.carbonEquivalentColumnM *= scale;
        }
        if (result.meltColumnM > 0.0) result.meltPotentialK *= potentialK / lookupK;
        return result;
    }
    const auto low = evaluateWaterSlice(water.lowSlice, lookupK, lidM, share);
    const auto high = evaluateWaterSlice(water.highSlice, lookupK, lidM, share);
    return capAndFinish(blendEvaluations(low, high, water.waterFrac));
}

DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare,
                                          double waterMassFraction, double basaltFraction) {
    return decompressionMelting(potentialK, lidM, buoyantShare, prepareMantleWaterLookup(waterMassFraction), basaltFraction);
}

double solveSelfConsistentMeltRoofM(double potentialK, double baseRoofM, double lidM,
                                    double overburdenM, const MantleWaterSliceLookup& water,
                                    double basaltFraction) {
    if (!(potentialK > 0.0) || !(basaltFraction > 0.0) || !std::isfinite(potentialK) || !std::isfinite(basaltFraction)
        || baseRoofM >= lidM)
        return baseRoofM;
    const double lookupK = potentialK - petrology::peridotiteDepletionShiftK(basaltFraction);
    if (!(lookupK > 0.0)) return baseRoofM;
    const double capacity = std::min(1.0, basaltFraction / petrology::PrimordialBasaltFraction);
    if (!water.tabulated) {
        double z = baseRoofM;
        for (int it = 0; it < 6; ++it) {
            const auto col = hydrousDecompressionMelting(lookupK, z, 0.0, water.waterMassFraction);
            const double meltM = std::min(col.meltColumnM, capacity * col.sourceFluxDepthM);
            const double nextZ = std::max(baseRoofM, overburdenM + meltM);
            if (std::abs(nextZ - z) <= 1.0) return nextZ;
            z = 0.5 * (z + nextZ);
        }
        return z;
    }

    // Precompute the 2 (dry) or 4 (hydrous) temperature-bracketed column pointers once before iterating.
    const auto resolveDry = [&](const MeltingSlice<DryDepthSegments>& sl,
                                const TabulatedColumn<DryDepthSegments>*& c0,
                                const TabulatedColumn<DryDepthSegments>*& c1, double& f) {
        if (lookupK <= sl.solidusPotentialK) { c0 = c1 = nullptr; f = 0.0; return; }
        const double idx = std::min(1.0, (lookupK - sl.solidusPotentialK) / (sl.liquidusPotentialK - sl.solidusPotentialK))
                         * DryPotentialSegments;
        const int t = std::min(int(idx), DryPotentialSegments - 1);
        c0 = &sl.columns[size_t(t)];
        c1 = &sl.columns[size_t(t + 1)];
        f = idx - double(t);
    };
    const auto resolveHyd = [&](const MeltingSlice<HydrousDepthSegments>& sl,
                                const TabulatedColumn<HydrousDepthSegments>*& c0,
                                const TabulatedColumn<HydrousDepthSegments>*& c1, double& f) {
        if (lookupK <= sl.solidusPotentialK) { c0 = c1 = nullptr; f = 0.0; return; }
        const double idx = std::min(1.0, (lookupK - sl.solidusPotentialK) / (sl.liquidusPotentialK - sl.solidusPotentialK))
                         * HydrousPotentialSegments;
        const int t = std::min(int(idx), HydrousPotentialSegments - 1);
        c0 = &sl.columns[size_t(t)];
        c1 = &sl.columns[size_t(t + 1)];
        f = idx - double(t);
    };

    const TabulatedColumn<DryDepthSegments>* d0 = nullptr, * d1 = nullptr;
    double df = 0.0;
    const TabulatedColumn<HydrousDepthSegments>* hL0 = nullptr, * hL1 = nullptr, * hH0 = nullptr, * hH1 = nullptr;
    double hLf = 0.0, hHf = 0.0;

    if (water.useDry) {
        resolveDry(dryMeltingSlice(), d0, d1, df);
        if (!d0) return baseRoofM;
    } else {
        const auto& grid = hydrousMeltingGrid();
        if (water.lowSlice == 0) resolveDry(dryMeltingSlice(), d0, d1, df);
        else resolveHyd(grid.slices[size_t(water.lowSlice - 1)], hL0, hL1, hLf);
        resolveHyd(grid.slices[size_t(water.highSlice - 1)], hH0, hH1, hHf);
        if (!d0 && !hL0 && !hH0) return baseRoofM;
    }

    double z = baseRoofM;
    for (int it = 0; it < 6; ++it) {
        double meltM = 0.0;
        double sourceDepthM = 0.0;
        const double clampedZ = std::max(0.0, z);
        if (water.useDry) {
            meltM = std::lerp(columnMassOnlyAt(*d0, z), columnMassOnlyAt(*d1, z), df);
            sourceDepthM = std::max(0.0, std::lerp(double(d0->onsetDepthM), double(d1->onsetDepthM), df) - clampedZ);
        } else {
            const double loM = (water.lowSlice == 0)
                ? (d0 ? std::lerp(columnMassOnlyAt(*d0, z), columnMassOnlyAt(*d1, z), df) : 0.0)
                : (hL0 ? std::lerp(columnMassOnlyAt(*hL0, z), columnMassOnlyAt(*hL1, z), hLf) : 0.0);
            const double loD = (water.lowSlice == 0)
                ? (d0 ? std::max(0.0, std::lerp(double(d0->onsetDepthM), double(d1->onsetDepthM), df) - clampedZ) : 0.0)
                : (hL0 ? std::max(0.0, std::lerp(double(hL0->onsetDepthM), double(hL1->onsetDepthM), hLf) - clampedZ) : 0.0);
            const double hiM = hH0 ? std::lerp(columnMassOnlyAt(*hH0, z), columnMassOnlyAt(*hH1, z), hHf) : 0.0;
            const double hiD = hH0 ? std::max(0.0, std::lerp(double(hH0->onsetDepthM), double(hH1->onsetDepthM), hHf) - clampedZ) : 0.0;
            meltM = std::lerp(loM, hiM, water.waterFrac);
            sourceDepthM = std::lerp(loD, hiD, water.waterFrac);
        }
        meltM = std::min(meltM, capacity * sourceDepthM);
        const double nextZ = std::max(baseRoofM, overburdenM + meltM);
        if (std::abs(nextZ - z) <= 1.0) return nextZ;
        z = 0.5 * (z + nextZ);
    }
    return z;
}

} // namespace derivean::sim
