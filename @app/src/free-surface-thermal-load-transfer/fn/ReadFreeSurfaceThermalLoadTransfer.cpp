#include "free-surface-thermal-load-transfer/fn/ReadFreeSurfaceThermalLoadTransfer.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"
#include "thermal-load-transfer/fn/EvaluateThermalLoadTransfer.hpp"

#include <array>
#include <utility>

namespace derivean::application::freeSurfaceThermalLoadTransfer {

std::optional<FreeSurfaceThermalLoadTransfer> readFreeSurfaceThermalLoadTransfer(
    std::span<const simulation::thermoelasticRestraint::ThermoelasticSection> channel,
    const simulation::thermoelasticRestraint::ThermoelasticRestraint& intact, double youngModulusPascals,
    double elapsedSeconds) {
    using freeSurfaceLab::channelGeometry;
    if (channel.size() < 3) return std::nullopt;
    const auto strip = channel.subspan(1, channel.size() - 2);
    auto onset = simulation::thermalFractureOnset::readThermalFractureOnset(
        strip, intact, channelGeometry.widthMeters / 2.0, freeSurfaceThermalOnset::lowerCoolingTensileStrengthPascals,
        elapsedSeconds);
    if (!onset) return std::nullopt;

    const std::array connectors{channel.front(), channel.back()};
    const auto transfer = simulation::thermalLoadTransfer::evaluateThermalLoadTransfer(
        connectors, strip, onset->sectionsAtThreshold, channelGeometry.cellLengthMeters, channelGeometry.widthMeters,
        youngModulusPascals, simulation::postImpact::olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter);
    if (!transfer) return std::nullopt;
    return FreeSurfaceThermalLoadTransfer{std::move(*onset), *transfer};
}

} // namespace derivean::application::freeSurfaceThermalLoadTransfer
