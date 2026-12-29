#pragma once

#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Blends precipitate optical properties continuously across the span's constituent mixture.
inline void evaluateSpanPrecipitateOptics(const StratifiedColumnSpan& span,
                                          const StratifiedContinuumMaterialCatalog& catalog,
                                          std::array<double, 3U>& precipitateAlbedoRedGreenBlueOut,
                                          double& precipitateAlbedoBlendScaleOut,
                                          double& precipitateRoughnessDeltaOut) noexcept {
    precipitateAlbedoRedGreenBlueOut = {0.0, 0.0, 0.0};
    precipitateAlbedoBlendScaleOut = 0.0;
    precipitateRoughnessDeltaOut = 0.0;
    const detail::ResolvedConstituentVolumeMix mix =
        detail::computeConstituentVolumeMix(span.constituentSolidMassFractions, span.materialPropertyRowIndex, catalog);
    for (std::uint32_t rowIndex = 0U; rowIndex < mix.activeRows; ++rowIndex) {
        const double volumeFraction = mix.volumeFractions[rowIndex];
        if (!(volumeFraction > 0.0)) {
            continue;
        }
        const ReactiveSoluteSpeciesRow& speciesRow =
            resolveReactiveSoluteRow(catalog, catalog.solidMaterialRows[rowIndex].primaryReactiveSpeciesRowIndex);
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            precipitateAlbedoRedGreenBlueOut[channel] +=
                volumeFraction * speciesRow.precipitateAlbedoRedGreenBlue[channel];
        }
        precipitateAlbedoBlendScaleOut += volumeFraction * speciesRow.precipitateAlbedoBlendScale;
        precipitateRoughnessDeltaOut += volumeFraction * speciesRow.precipitateRoughnessDelta;
    }
}

} // namespace derivean::engine::stratifiedContinuum
