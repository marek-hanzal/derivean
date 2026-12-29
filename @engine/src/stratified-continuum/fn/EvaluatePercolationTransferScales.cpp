#include "stratified-continuum/fn/EvaluatePercolationTransferScales.hpp"

#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/PreparePercolationHydraulics.hpp"

#include <array>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum::detail {

void selectAcceptedCarrierRowsAndTransferScales(
    const StratifiedMatterVolume& volume, const std::vector<PreparedSpanHydraulics>& hydraulics,
    const StratifiedContinuumMaterialCatalog& catalog, const StratifiedEvolutionParameters& parameters,
    double substepDeltaSeconds, std::vector<std::uint32_t>& acceptedCarrierRowForSpanOut,
    std::vector<double>& donorScaleFactorsOut, std::vector<double>& receiverScaleFactorsOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t spanCount = volume.spans.size();
    acceptedCarrierRowForSpanOut.assign(spanCount, 0U);
    donorScaleFactorsOut.assign(spanCount, 1.0);
    receiverScaleFactorsOut.assign(spanCount, 1.0);

    // Select canonical incoming carrier fluid row for dry spans so distinct fluids never mix or transmute.
    runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
             spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
            if (!hydraulics[spanIndex].isEffectivelyDry || hydraulics[spanIndex].isIsolatedDry) {
                acceptedCarrierRowForSpanOut[spanIndex] = hydraulics[spanIndex].carrierFluidPropertyRowIndex;
                continue;
            }
            std::array<double, maximumCarrierFluidRows> incomingVolumes{};
            double rawRechargeVolume = 0.0;
            double rawRechargeMass = 0.0;
            double rawSeepage = 0.0;
            double rawEvaporation = 0.0;
            computeSpanRawBoundaryRates(spanIndex, volume, hydraulics[spanIndex], catalog, parameters,
                                        substepDeltaSeconds, rawRechargeVolume, rawRechargeMass, rawSeepage,
                                        rawEvaporation);
            if (rawRechargeVolume > 0.0 &&
                parameters.topSurfaceRechargeCarrierFluidRowIndex < maximumCarrierFluidRows) {
                incomingVolumes[parameters.topSurfaceRechargeCarrierFluidRowIndex] += rawRechargeVolume;
            }
            visitCanonicalSpanContacts(
                columnIndex, spanIndex, volume,
                [&](std::size_t neighborSpanIndex, double centerDistanceMeters, double areaRatio, bool isVertical) {
                    const SymmetricContactTransfer contact = evaluateSymmetricSpanContactTransfer(
                        spanIndex, neighborSpanIndex, centerDistanceMeters, areaRatio, isVertical, substepDeltaSeconds,
                        volume.spans, hydraulics, catalog);
                    if (contact.rawFluidVolumeDepthTransferMeters > 0.0 && contact.receiverSpanIndex == spanIndex &&
                        contact.donorCarrierFluidRowIndex < maximumCarrierFluidRows) {
                        incomingVolumes[contact.donorCarrierFluidRowIndex] += contact.rawFluidVolumeDepthTransferMeters;
                    }
                });
            std::uint32_t selectedRow = hydraulics[spanIndex].carrierFluidPropertyRowIndex;
            double bestVolume = 0.0;
            for (std::uint32_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
                if (incomingVolumes[rowIndex] > bestVolume) {
                    bestVolume = incomingVolumes[rowIndex];
                    selectedRow = rowIndex;
                }
            }
            acceptedCarrierRowForSpanOut[spanIndex] = selectedRow;
        }
    });

    // Compute proportional donor mass caps and receiver pore-volume caps.
    runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
             spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
            if (hydraulics[spanIndex].isIsolatedDry) {
                continue;
            }
            double rawOutflowMass = 0.0;
            double rawInflowVolumeDepth = 0.0;
            double rawRechargeVolume = 0.0;
            double rawRechargeMass = 0.0;
            double rawSeepage = 0.0;
            double rawEvaporation = 0.0;
            computeSpanRawBoundaryRates(spanIndex, volume, hydraulics[spanIndex], catalog, parameters,
                                        substepDeltaSeconds, rawRechargeVolume, rawRechargeMass, rawSeepage,
                                        rawEvaporation);
            if (parameters.topSurfaceRechargeCarrierFluidRowIndex == acceptedCarrierRowForSpanOut[spanIndex]) {
                rawInflowVolumeDepth += rawRechargeVolume;
            }
            rawOutflowMass += rawSeepage + rawEvaporation;

            visitCanonicalSpanContacts(
                columnIndex, spanIndex, volume,
                [&](std::size_t neighborSpanIndex, double centerDistanceMeters, double areaRatio, bool isVertical) {
                    const SymmetricContactTransfer contact = evaluateSymmetricSpanContactTransfer(
                        spanIndex, neighborSpanIndex, centerDistanceMeters, areaRatio, isVertical, substepDeltaSeconds,
                        volume.spans, hydraulics, catalog);
                    if (contact.rawFluidMassTransferKilogramsPerSquareMeter <= 0.0 ||
                        contact.donorCarrierFluidRowIndex != acceptedCarrierRowForSpanOut[contact.receiverSpanIndex]) {
                        return;
                    }
                    if (contact.donorSpanIndex == spanIndex) {
                        rawOutflowMass += contact.rawFluidMassTransferKilogramsPerSquareMeter;
                    } else if (contact.receiverSpanIndex == spanIndex) {
                        rawInflowVolumeDepth += contact.rawFluidVolumeDepthTransferMeters;
                    }
                });

            const double availableOutMass = hydraulics[spanIndex].availableFluidMassKilogramsPerSquareMeter;
            const double availableInVolume = hydraulics[spanIndex].remainingPoreVolumeDepthMeters;
            donorScaleFactorsOut[spanIndex] =
                rawOutflowMass > availableOutMass && rawOutflowMass > 0.0 ? (availableOutMass / rawOutflowMass) : 1.0;
            receiverScaleFactorsOut[spanIndex] = rawInflowVolumeDepth > availableInVolume && rawInflowVolumeDepth > 0.0
                                                     ? (availableInVolume / rawInflowVolumeDepth)
                                                     : 1.0;
        }
    });
}

} // namespace derivean::engine::stratifiedContinuum::detail
