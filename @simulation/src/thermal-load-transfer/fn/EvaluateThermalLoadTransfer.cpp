#include "thermal-load-transfer/fn/EvaluateThermalLoadTransfer.hpp"

#include "parallel-brittle-bonds/fn/EvaluateParallelBondLoading.hpp"
#include "thermal-fracture-release/fn/MeasureThermalCutSurfaceWork.hpp"
#include "thermoelastic-restraint/fn/EvaluateThermoelasticRestraint.hpp"
#include "unilateral-strip-contact/fn/EvaluateUnilateralStripContact.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::thermalLoadTransfer {

std::optional<ThermalLoadTransfer> evaluateThermalLoadTransfer(
    std::span<const thermoelasticRestraint::ThermoelasticSection> connectors,
    std::span<const thermoelasticRestraint::ThermoelasticSection> strip,
    std::span<const std::size_t> cutSections,
    double sectionLengthMeters, double totalWidthMeters, double youngModulusPascals,
    double singleFaceEnergyJoulesPerSquareMeter) noexcept {
    using namespace thermoelasticRestraint;
    using namespace parallelBrittleBonds;
    const auto connectorSeries = evaluateThermoelasticRestraint(connectors, sectionLengthMeters, youngModulusPascals);
    const auto stripSeries = evaluateThermoelasticRestraint(strip, sectionLengthMeters, youngModulusPascals);
    const double stripWidthMeters = totalWidthMeters / 2.0;
    const auto surfaceWork = thermalFractureRelease::measureThermalCutSurfaceWork(
        strip, cutSections, stripWidthMeters, singleFaceEnergyJoulesPerSquareMeter);
    if (!connectorSeries || !stripSeries || !surfaceWork) return std::nullopt;

    const double driverStiffness = totalWidthMeters / connectorSeries->complianceSquareMetersPerNewton;
    const double stripStiffness = stripWidthMeters / stripSeries->complianceSquareMetersPerNewton;
    const double imposedOpening = -connectorSeries->freeExtensionMeters - stripSeries->freeExtensionMeters;
    if (!std::isfinite(driverStiffness + 2.0 * stripStiffness) || driverStiffness <= 0.0 || stripStiffness <= 0.0 ||
        !std::isfinite(imposedOpening) || imposedOpening <= 0.0) return std::nullopt;

    const auto intact = sampleIntactParallelBondLoading(
        ParallelBondLoading{driverStiffness, {stripStiffness, stripStiffness}, {}}, imposedOpening, 0.0);
    const auto cut = unilateralStripContact::evaluateUnilateralStripContact(driverStiffness, stripStiffness, imposedOpening);
    if (!cut || !std::isfinite(intact.elasticEnergyJoules)) return std::nullopt;
    const double energyRelease = intact.elasticEnergyJoules - cut->elasticEnergyJoules;
    const bool opens = energyRelease >= *surfaceWork;
    const double neighborForceAfter = opens ? cut->neighborAxialForceNewtons : intact.supportForceNewtons[1];

    const ThermoelasticRestraint neighborBefore{.axialForceNewtonsPerMeter = intact.supportForceNewtons[1] / stripWidthMeters};
    const ThermoelasticRestraint neighborAfter{.axialForceNewtonsPerMeter = neighborForceAfter / stripWidthMeters};
    double peakBeforePascals = 0.0;
    double peakAfterPascals = 0.0;
    for (const auto& section : strip) {
        peakBeforePascals = std::max(peakBeforePascals, heldPeakStressPascals(section, neighborBefore));
        peakAfterPascals = std::max(peakAfterPascals, heldPeakStressPascals(section, neighborAfter));
    }
    if (!std::isfinite(peakBeforePascals) || !std::isfinite(peakAfterPascals)) return std::nullopt;

    return ThermalLoadTransfer{
        .weakStripOpens = opens,
        .weakAxialForceAfterNewtons = opens ? 0.0 : intact.supportForceNewtons[0],
        .neighborAxialForceBeforeNewtons = intact.supportForceNewtons[1],
        .neighborAxialForceAfterNewtons = neighborForceAfter,
        .neighborPeakTensionBeforePascals = peakBeforePascals,
        .neighborPeakTensionAfterPascals = peakAfterPascals,
        .elasticEnergyBeforeJoules = intact.elasticEnergyJoules,
        .elasticEnergyAfterJoules = opens ? cut->elasticEnergyJoules : intact.elasticEnergyJoules,
        .newSurfaceEnergyJoules = opens ? *surfaceWork : 0.0,
        .unallocatedReleaseJoules = opens ? energyRelease - *surfaceWork : 0.0,
        .restraint = {driverStiffness, stripStiffness, imposedOpening},
    };
}

} // namespace derivean::simulation::thermalLoadTransfer
