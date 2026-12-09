#include "free-surface-thermal-load-transfer/fn/ReadFreeSurfaceThermalLoadTransfer.hpp"

#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"
#include "free-surface-crack-fill/fn/PrepareFreeSurfaceCrackFill.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"
#include "thermal-fracture-onset/fn/ReadThermalFractureOnset.hpp"
#include "thermal-load-transfer/fn/EvaluateThermalLoadTransfer.hpp"

#include <array>
#include <utility>
#include <vector>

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
    using namespace simulation::crackBridgeTension;
    std::optional<CrackBridgeTension> annealedBridgeTrial;
    if (transfer->weakStripOpens) {
        std::vector<double> bondedAreasSquareMeters;
        bondedAreasSquareMeters.reserve(onset->sectionsAtThreshold.size());
        for (const std::size_t section : onset->sectionsAtThreshold) {
            bondedAreasSquareMeters.push_back(strip[section].thicknessMeters * (channelGeometry.widthMeters / 2.0));
        }
        const auto& restraint = transfer->restraint;
        annealedBridgeTrial = evaluateCrackBridgeTension(
            restraint.connectorStiffnessNewtonsPerMeter, restraint.stripStiffnessNewtonsPerMeter,
            bondedAreasSquareMeters,
            annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter, annealedGlassBridgeTensileStrengthPascals,
            restraint.restrainedContractionMeters);
    }
    auto fillTrial = transfer->weakStripOpens ? freeSurfaceCrackFill::prepareFreeSurfaceCrackFill(
        strip, onset->sectionsAtThreshold, transfer->restraint) : std::nullopt;
    return FreeSurfaceThermalLoadTransfer{std::move(*onset), *transfer, annealedBridgeTrial, std::move(fillTrial)};
}

} // namespace derivean::application::freeSurfaceThermalLoadTransfer
