#include "sphere/fn/MantleMelting.hpp"

#include "core/fn/Exact.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/ArcPetrology.hpp"
#include "sphere/fn/MagmaticWater.hpp"
#include "sphere/fn/PlanetCarbon.hpp"
#include "sphere/fn/PlanetHeat.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <vector>

namespace derivean::sim {
namespace {

// Katz et al. (2003), Table 3, dry comparison range, credits/planet.md.
// Integrate the supported shallow column if melting has already begun at its base.
constexpr double MaximumPressure = 4.0e9;
constexpr double PressurePerMetre = MantleDensity * Gravity;
constexpr double MaximumDepth = MaximumPressure / PressurePerMetre;

// Katz et al. (2003), Eq. 23 and Table 2. Use the solid reference expansivity
// and density through the partially molten column, retaining the entropy of fusion.
constexpr double Adiabat = 40.0e-6 / (MantleDensity * SilicateHeatCapacity);
constexpr double EntropyRatio = 300.0 / SilicateHeatCapacity;

constexpr int PotentialSegments = 512;
constexpr int DepthSegments = 128;

struct MeltMoment {
    double mass{};
    double thermal{};
    double water{};
    double carbon{};
};

struct MeltIntegral {
    MeltMoment uniform;
    MeltMoment depth;
};

struct MeltingColumn {
    double onsetDepthM{};
    std::array<MeltIntegral, DepthSegments + 1> integrals{};
};

struct MeltingTable {
    double solidusPotentialK;
    double liquidusPotentialK;
    std::vector<MeltingColumn> columns;
};

constexpr double ascentAt(int index) {
    const double share = double(index) / DepthSegments;
    return share * share;
}

double onsetPressure(double potentialK) {
    const auto solidusPotential = [](double pressure) {
        return dryPeridotiteCurve(pressure).solidus * exact::exp(-Adiabat * pressure);
    };
    static const double baseSolidus = solidusPotential(MaximumPressure);
    if (potentialK >= baseSolidus) return MaximumPressure;
    double low = 0.0, high = MaximumPressure;
    // The solidus in potential-temperature coordinates rises across this
    // shallow interval. The bracket excludes the polynomial's deeper branch.
    for (int i = 0; i < 32; ++i) {
        const double middle = std::midpoint(low, high);
        if (potentialK > solidusPotential(middle)) low = middle;
        else high = middle;
    }
    return std::midpoint(low, high);
}

double thermalMoment(double meltFraction) {
    return -exact::expm1(-EntropyRatio * meltFraction) / EntropyRatio;
}

MeltMoment blendMoments(MeltMoment low, MeltMoment high, double fraction) {
    return {std::lerp(low.mass, high.mass, fraction), std::lerp(low.thermal, high.thermal, fraction),
            std::lerp(low.water, high.water, fraction), std::lerp(low.carbon, high.carbon, fraction)};
}

MeltMoment integrateMoment(MeltMoment prefix, MeltMoment previous, MeltMoment next, double span) {
    const double half = 0.5 * span;
    return {prefix.mass + (previous.mass + next.mass) * half,
            prefix.thermal + (previous.thermal + next.thermal) * half,
            prefix.water + (previous.water + next.water) * half,
            prefix.carbon + (previous.carbon + next.carbon) * half};
}

MeltMoment adiabaticMelt(double potentialK, double pressure) {
    const auto curve = dryPeridotiteCurve(pressure);
    const double unmeltedK = potentialK * exact::exp(Adiabat * pressure);
    if (unmeltedK <= curve.solidus) return {};
    static const double fullMeltCooling = exact::exp(-EntropyRatio);
    static const double fullThermalMoment = thermalMoment(1.0);
    if (unmeltedK * fullMeltCooling >= curve.liquidus) return {1.0, fullThermalMoment, 1.0, 1.0};
    double low = 0.0, high = equilibriumPeridotiteMeltFraction(curve, unmeltedK);
    // F lowers the adiabat by exp(-ΔS F/cp). The equilibrium prediction
    // decreases with F, so this intersection has a unique root.
    for (int i = 0; i < 22; ++i) {
        const double middle = std::midpoint(low, high);
        const double cooledK = unmeltedK * exact::exp(-EntropyRatio * middle);
        if (equilibriumPeridotiteMeltFraction(curve, cooledK) > middle) low = middle;
        else high = middle;
    }
    const double melt = std::midpoint(low, high);
    return {melt, thermalMoment(melt), batchMeltWaterFraction(melt), batchMeltCarbonFraction(melt)};
}

const MeltingTable& meltingTable() {
    static const MeltingTable table = [] {
        // Across the shallow range the fully molten adiabat reaches the
        // liquidus last at the highest pressure.
        const double liquidusPotential = dryPeridotiteCurve(MaximumPressure).liquidus *
                                         exact::exp(EntropyRatio - Adiabat * MaximumPressure);
        MeltingTable result{dryPeridotiteCurve(0.0).solidus, liquidusPotential,
                            std::vector<MeltingColumn>(PotentialSegments + 1)};
        // Tabulate prefix integrals along normalized ascent from the onset.
        // The grid is finer near the solidus, where trace-water extraction changes quickly.
        for (int t = 1; t < PotentialSegments; ++t) {
            const double potential = std::lerp(result.solidusPotentialK, result.liquidusPotentialK,
                                               double(t) / PotentialSegments);
            const double onset = onsetPressure(potential);
            auto& column = result.columns[t];
            column.onsetDepthM = onset / PressurePerMetre;
            MeltMoment previous = onset == MaximumPressure ? adiabaticMelt(potential, onset) : MeltMoment{};
            for (int d = 1; d <= DepthSegments; ++d) {
                const double q = ascentAt(d);
                const auto current = adiabaticMelt(potential, onset * (1.0 - q));
                const double span = q - ascentAt(d - 1);
                const auto& accumulated = column.integrals[d - 1];
                const auto uniform = integrateMoment(accumulated.uniform, previous, current, span);
                column.integrals[d] = {uniform, integrateMoment(accumulated.depth, accumulated.uniform, uniform, span)};
                previous = current;
            }
        }

        auto& full = result.columns.back();
        full.onsetDepthM = MaximumDepth;
        const double moltenThermalMoment = thermalMoment(1.0);
        for (int d = 1; d <= DepthSegments; ++d) {
            const double q = ascentAt(d);
            const double first = 0.5 * q * q;
            full.integrals[d] = {{q, q * moltenThermalMoment, q, q}, {first, first * moltenThermalMoment, first, first}};
        }
        return result;
    }();
    return table;
}

MeltIntegral integralAt(const MeltingColumn& column, double q, bool depthWeighted) {
    const int d = std::min(int(std::sqrt(q) * DepthSegments), DepthSegments - 1);
    const double low = ascentAt(d);
    const double fraction = std::clamp((q - low) / (ascentAt(d + 1) - low), 0.0, 1.0);
    const auto& prefix = column.integrals[d];
    const auto uniform = blendMoments(prefix.uniform, column.integrals[d + 1].uniform, fraction);
    return {uniform, depthWeighted ? integrateMoment(prefix.depth, prefix.uniform, uniform, q - low) : MeltMoment{}};
}

MeltMoment meltAtDepth(const MeltingColumn& column, double q, double onsetM, double buoyantShare) {
    const auto total = integralAt(column, q, buoyantShare > 0.0);
    if (buoyantShare <= 0.0) return total.uniform;

    // The roof is at q, so the sheared branch weights each contribution by
    // min(1, onsetM * (q - ascent) / shear depth). Integrating the prefix
    // once more gives that first moment. A deeper shell uses the difference
    // of prefixes at the lid and one shear depth below it to cap the weight.
    const double relativeShearDepth = AsthenosphereShearDepthM / onsetM;
    const double cappedQ = std::max(0.0, q - relativeShearDepth);
    const auto below = cappedQ > 0.0 ? integralAt(column, cappedQ, true).depth : MeltMoment{};
    const MeltMoment buoyant{(total.depth.mass - below.mass) / relativeShearDepth,
                            (total.depth.thermal - below.thermal) / relativeShearDepth,
                            (total.depth.water - below.water) / relativeShearDepth,
                            (total.depth.carbon - below.carbon) / relativeShearDepth};
    return blendMoments(total.uniform, buoyant, buoyantShare);
}

} // namespace

DecompressionMelting decompressionMelting(double potentialK, double lidM, double buoyantShare) {
    if (!(potentialK > 0.0) || !std::isfinite(potentialK) || !std::isfinite(lidM) ||
        !std::isfinite(buoyantShare) || lidM >= MaximumDepth)
        return {};
    const auto& table = meltingTable();
    if (potentialK <= table.solidusPotentialK) return {};

    const double temperatureShare = std::min(1.0, (potentialK - table.solidusPotentialK) /
                                                   (table.liquidusPotentialK - table.solidusPotentialK));
    const double index = temperatureShare * PotentialSegments;
    const int t = std::min(int(index), PotentialSegments - 1);
    const double fraction = index - t;
    const auto& low = table.columns[t];
    const auto& high = table.columns[t + 1];
    const double onset = std::lerp(low.onsetDepthM, high.onsetDepthM, fraction);
    const double depth = onset - std::max(0.0, lidM);
    if (depth <= 0.0) return {};
    const double q = depth / onset;
    const double share = std::clamp(buoyantShare, 0.0, 1.0);
    const auto moments = blendMoments(meltAtDepth(low, q, onset, share), meltAtDepth(high, q, onset, share), fraction);
    const double meltColumn = std::min(depth, onset * moments.mass);
    const double waterColumn = std::min(depth, onset * moments.water);
    const double carbonColumn = std::min(depth, onset * moments.carbon);
    // Integration by parts gives the divergence-weighted moments of F and
    // G(F), with G' equal to the latent-cooled potential temperature.
    const double meltPotential = moments.mass > 0.0 ? potentialK * (moments.thermal / moments.mass) : 0.0;
    // The entering radial speed integrates the same divergence profile from
    // the lid to the base of the column, without multiplying by melt fraction.
    const double shearedDepth = std::min(depth, AsthenosphereShearDepthM);
    const double buoyantFluxDepth = depth - shearedDepth + 0.5 * shearedDepth * (shearedDepth / AsthenosphereShearDepthM);
    const double sourceFluxDepth = std::lerp(depth, buoyantFluxDepth, share);
    return {depth, meltColumn, meltPotential, waterColumn, carbonColumn, sourceFluxDepth};
}

} // namespace derivean::sim
