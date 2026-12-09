#include "post-impact-patch-heat/fn/ExchangePostImpactPatchHeat.hpp"

#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-patch-heat/fn/SolvePatchFaceHeat.hpp"
#include "post-impact-surface-patch/constant/PostImpactColumnWidth.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace derivean::simulation::postImpact {

namespace {

using mixtureRadialCooling::MixtureCoolingShell;
using mixtureCooling::MixtureEquilibrium;

[[nodiscard]] std::optional<PatchFaceHeat> exchangeShell(const mixtureCooling::MixtureEnthalpyTable& table,
    std::array<MixtureCoolingShell*, 3> shells, double faceConductanceTimesSeconds) noexcept {
    std::array<MixtureEquilibrium, 3> trial{shells[0]->equilibrium, shells[1]->equilibrium, shells[2]->equilibrium};
    if (trial[0].temperatureKelvin == trial[1].temperatureKelvin &&
        trial[1].temperatureKelvin == trial[2].temperatureKelvin) return PatchFaceHeat{};
    PatchFaceHeat faceHeat;
    constexpr int maximumIterations = 2 * std::numeric_limits<double>::digits;
    constexpr double temperatureTolerance = 32.0 * std::numeric_limits<double>::epsilon();
    using PhaseBranches = std::array<std::pair<std::size_t, double>, 3>;
    std::optional<PhaseBranches> lastBranches;
    std::optional<PhaseBranches> earlierBranches;
    for (int attempt = 0; attempt < maximumIterations; ++attempt) {
        const auto nextHeat = solvePatchFaceHeat(trial, faceHeat, faceConductanceTimesSeconds);
        const auto previousChange = patchColumnEnthalpyChanges(faceHeat);
        const auto change = patchColumnEnthalpyChanges(nextHeat);
        bool converged = true;
        for (std::size_t column = 0; column < shells.size(); ++column) {
            const auto& shell = *shells[column];
            const double predictedTemperature = trial[column].temperatureKelvin +
                trial[column].temperatureSlopeKelvinPerJoule * (change[column] - previousChange[column]);
            const auto equilibrium = mixtureRadialCooling::equilibrateCoolingShell(table, shell,
                shell.initialEnthalpyJoulesPerSquareMeter + (shell.enthalpyChangeJoulesPerSquareMeter + change[column]),
                trial[column].upperEnthalpyKnotIndex);
            if (!equilibrium) return std::nullopt;
            trial[column] = *equilibrium;
            converged &= std::abs(predictedTemperature - equilibrium->temperatureKelvin) <=
                temperatureTolerance * std::max(1.0, std::abs(equilibrium->temperatureKelvin));
        }
        if (converged) {
            for (std::size_t column = 0; column < shells.size(); ++column) {
                shells[column]->enthalpyChangeJoulesPerSquareMeter += change[column];
                shells[column]->equilibrium = trial[column];
            }
            return nextHeat;
        }
        faceHeat = nextHeat;
        if (attempt < 2) continue;
        PhaseBranches branches{};
        for (std::size_t column = 0; column < branches.size(); ++column) {
            branches[column] = {trial[column].upperEnthalpyKnotIndex, trial[column].temperatureSlopeKelvinPerJoule};
        }
        if (branches == lastBranches || branches == earlierBranches) return std::nullopt;
        earlierBranches = lastBranches;
        lastBranches = branches;
    }
    return std::nullopt;
}

} // namespace

std::optional<PatchFaceHeat> exchangePostImpactPatchHeat(const mixtureCooling::MixtureEnthalpyTable& table,
    std::span<MixtureCoolingShell> center, std::span<MixtureCoolingShell> sides, std::span<MixtureCoolingShell> corners,
    double stepSeconds) noexcept {
    constexpr double mantleDepthMeters = surfaceRadiusMeters - coreRadiusMeters;
    const double conductanceTimesSecondsPerDepth = mantleConductivityWattsPerMeterKelvin * stepSeconds /
        (postImpactColumnWidthMeters * postImpactColumnWidthMeters);
    PatchFaceHeat total;
    double previousDepth = 0.0;
    for (std::size_t shell = 0; shell < center.size(); ++shell) {
        const double depth = center[shell].inwardBoundaryDepthMeters;
        if (depth > mantleDepthMeters) break;
        // Face width and centroid spacing shrink by the same radius ratio.
        const auto heat = exchangeShell(table, {&center[shell], &sides[shell], &corners[shell]},
            (depth - previousDepth) * conductanceTimesSecondsPerDepth);
        if (!heat) return std::nullopt;
        total.centerToSideJoulesPerSquareMeter += heat->centerToSideJoulesPerSquareMeter;
        total.sideToCornerJoulesPerSquareMeter += heat->sideToCornerJoulesPerSquareMeter;
        previousDepth = depth;
    }
    return total;
}

} // namespace derivean::simulation::postImpact
