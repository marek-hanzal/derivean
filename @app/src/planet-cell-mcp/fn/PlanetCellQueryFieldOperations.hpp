#pragma once

#include "crust-evolution/schema/CrustCellState.hpp"
#include "planet-cell-mcp/constant/PlanetCellQueryFieldDescriptors.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryField.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryOrder.hpp"
#include "planet-cell-mcp/schema/PlanetCellVerticalFlowFilter.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyCellState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "tectonic-plates/schema/TectonicPlateCellState.hpp"

#include <optional>
#include <string_view>

namespace derivean::application {

[[nodiscard]] inline std::optional<PlanetCellQueryField> parsePlanetCellQueryField(std::string_view name) noexcept {
    for (const auto& descriptor : planetCellQueryFieldDescriptors) {
        if (descriptor.name == name) {
            return descriptor.field;
        }
    }
    return std::nullopt;
}

[[nodiscard]] inline std::string_view planetCellQueryFieldName(PlanetCellQueryField field) noexcept {
    for (const auto& descriptor : planetCellQueryFieldDescriptors) {
        if (descriptor.field == field) {
            return descriptor.name;
        }
    }
    return "mantlePotentialTemperatureKelvin";
}

[[nodiscard]] inline std::string_view planetCellQueryFieldUnit(PlanetCellQueryField field) noexcept {
    for (const auto& descriptor : planetCellQueryFieldDescriptors) {
        if (descriptor.field == field) {
            return descriptor.unit;
        }
    }
    return "K";
}

[[nodiscard]] inline double readPlanetCellFieldValue(
    const simulation::secularThermal::SecularThermalCellState& cell,
    const simulation::tectonicPlates::TectonicPlateCellState* plateCell,
    const simulation::crustEvolution::CrustCellState* crustCell,
    const simulation::planetaryIsostasy::PlanetaryIsostasyCellState* isostasyCell,
    PlanetCellQueryField field) noexcept {
    switch (field) {
    case PlanetCellQueryField::MantlePotentialTemperatureKelvin:
        return cell.mantlePotentialTemperatureKelvin;
    case PlanetCellQueryField::LowerMantlePotentialTemperatureKelvin:
        return cell.lowerMantlePotentialTemperatureKelvin;
    case PlanetCellQueryField::MantleColumnEnthalpyJoulesPerSquareMeter:
        return cell.mantleColumnEnthalpyJoulesPerSquareMeter;
    case PlanetCellQueryField::UpperMantleColumnEnthalpyJoulesPerSquareMeter:
        return cell.upperMantleColumnEnthalpyJoulesPerSquareMeter;
    case PlanetCellQueryField::LowerMantleColumnEnthalpyJoulesPerSquareMeter:
        return cell.lowerMantleColumnEnthalpyJoulesPerSquareMeter;
    case PlanetCellQueryField::UpperMantleColumnMassKilogramsPerSquareMeter:
        return cell.upperMantleColumnMassKilogramsPerSquareMeter;
    case PlanetCellQueryField::UpperMantleRadiogenicMassPerSquareMeter:
        return cell.upperMantleRadiogenicMassPerSquareMeter;
    case PlanetCellQueryField::LowerMantleRadiogenicMassPerSquareMeter:
        return cell.lowerMantleRadiogenicMassPerSquareMeter;
    case PlanetCellQueryField::SurfaceTemperatureKelvin:
        return cell.surfaceTemperatureKelvin;
    case PlanetCellQueryField::MantleMeltFraction:
        return cell.mantleMeltFraction;
    case PlanetCellQueryField::GeothermalHeatFluxWattsPerSquareMeter:
        return cell.geothermalHeatFluxWattsPerSquareMeter;
    case PlanetCellQueryField::MantleToCrustHeatFluxWattsPerSquareMeter:
        return cell.mantleToCrustHeatFluxWattsPerSquareMeter;
    case PlanetCellQueryField::CoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter:
        return cell.coreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter;
    case PlanetCellQueryField::AbsorbedSolarFluxWattsPerSquareMeter:
        return cell.absorbedSolarFluxWattsPerSquareMeter;
    case PlanetCellQueryField::OutgoingLongwaveFluxWattsPerSquareMeter:
        return cell.outgoingLongwaveFluxWattsPerSquareMeter;
    case PlanetCellQueryField::ThermalLithosphereThicknessMeters:
        return cell.thermalLithosphereThicknessMeters;
    case PlanetCellQueryField::MantleDynamicViscosityPascalSeconds:
        return cell.mantleDynamicViscosityPascalSeconds;
    case PlanetCellQueryField::MantleConvectionPotentialPascals:
        return cell.mantleConvectionPotentialPascals;
    case PlanetCellQueryField::MantleHorizontalSpeedMetersPerSecond:
        return cell.mantleHorizontalSpeedMetersPerSecond;
    case PlanetCellQueryField::MantleUpwellingVelocityMetersPerSecond:
        return cell.mantleUpwellingVelocityMetersPerSecond;
    case PlanetCellQueryField::LithosphereStressPascals:
        return plateCell != nullptr ? plateCell->lithosphereStressPascals : 0.0;
    case PlanetCellQueryField::LithosphereYieldStrengthPascals:
        return plateCell != nullptr ? plateCell->lithosphereYieldStrengthPascals : 0.0;
    case PlanetCellQueryField::LithosphereDamage:
        return plateCell != nullptr ? plateCell->lithosphereDamage : 0.0;
    case PlanetCellQueryField::PlateSpeedMetersPerSecond:
        return plateCell != nullptr ? plateCell->plateSpeedMetersPerSecond : 0.0;
    case PlanetCellQueryField::OceanicBasaltMassPerSquareMeter:
        return crustCell != nullptr ? crustCell->oceanicBasaltMassPerSquareMeter : 0.0;
    case PlanetCellQueryField::ContinentalFelsicMassPerSquareMeter:
        return crustCell != nullptr ? crustCell->continentalFelsicMassPerSquareMeter : 0.0;
    case PlanetCellQueryField::SedimentMassPerSquareMeter:
        return crustCell != nullptr ? crustCell->sedimentMassPerSquareMeter : 0.0;
    case PlanetCellQueryField::CrustThicknessMeters:
        return crustCell != nullptr ? crustCell->crustThicknessMeters : 0.0;
    case PlanetCellQueryField::ContinentalCrustFraction:
        return crustCell != nullptr ? crustCell->continentalCrustFraction : 0.0;
    case PlanetCellQueryField::MeanCrustDensityKilogramsPerCubicMeter:
        return crustCell != nullptr ? crustCell->meanCrustDensityKilogramsPerCubicMeter : 0.0;
    case PlanetCellQueryField::LithosphereAgeSeconds:
        return crustCell != nullptr ? crustCell->lithosphereAgeSeconds : 0.0;
    case PlanetCellQueryField::HotspotVolcanicFluxKilogramsPerSquareMeterSecond:
        return crustCell != nullptr ? crustCell->hotspotVolcanicFluxKilogramsPerSquareMeterSecond : 0.0;
    case PlanetCellQueryField::ArcMagmatismFluxKilogramsPerSquareMeterSecond:
        return crustCell != nullptr ? crustCell->arcMagmatismFluxKilogramsPerSquareMeterSecond : 0.0;
    case PlanetCellQueryField::OrogenicThickeningRateMetersPerSecond:
        return crustCell != nullptr ? crustCell->orogenicThickeningRateMetersPerSecond : 0.0;
    case PlanetCellQueryField::CrustColumnEnthalpyJoulesPerSquareMeter:
        return crustCell != nullptr ? crustCell->crustColumnEnthalpyJoulesPerSquareMeter : 0.0;
    case PlanetCellQueryField::CrustRadiogenicMassPerSquareMeter:
        return crustCell != nullptr ? crustCell->crustRadiogenicMassPerSquareMeter : 0.0;
    case PlanetCellQueryField::CrustMeanTemperatureKelvin:
        return crustCell != nullptr ? crustCell->crustMeanTemperatureKelvin : 0.0;
    case PlanetCellQueryField::CrustRadiogenicHeatFluxWattsPerSquareMeter:
        return crustCell != nullptr ? crustCell->crustRadiogenicHeatFluxWattsPerSquareMeter : 0.0;
    case PlanetCellQueryField::SlabCoolingHeatFluxWattsPerSquareMeter:
        return crustCell != nullptr ? crustCell->slabCoolingHeatFluxWattsPerSquareMeter : 0.0;
    case PlanetCellQueryField::SurfaceElevationMeters:
        return isostasyCell != nullptr ? isostasyCell->surfaceElevationMeters : 0.0;
    case PlanetCellQueryField::EquilibriumElevationMeters:
        return isostasyCell != nullptr ? isostasyCell->equilibriumElevationMeters : 0.0;
    case PlanetCellQueryField::AiryCrustalBuoyancyMeters:
        return isostasyCell != nullptr ? isostasyCell->airyCrustalBuoyancyMeters : 0.0;
    case PlanetCellQueryField::ThermalPrattSubsidenceMeters:
        return isostasyCell != nullptr ? isostasyCell->thermalPrattSubsidenceMeters : 0.0;
    case PlanetCellQueryField::DynamicTopographyMeters:
        return isostasyCell != nullptr ? isostasyCell->dynamicTopographyMeters : 0.0;
    case PlanetCellQueryField::TrenchFlexureMeters:
        return isostasyCell != nullptr ? isostasyCell->trenchFlexureMeters : 0.0;
    case PlanetCellQueryField::MohoDepthMeters:
        return isostasyCell != nullptr ? isostasyCell->mohoDepthMeters : 0.0;
    case PlanetCellQueryField::IsostaticAdjustmentRateMetersPerSecond:
        return isostasyCell != nullptr ? isostasyCell->isostaticAdjustmentRateMetersPerSecond : 0.0;
    }
    return cell.mantlePotentialTemperatureKelvin;
}

[[nodiscard]] inline std::optional<PlanetCellQueryOrder> parsePlanetCellQueryOrder(std::string_view name) noexcept {
    if (name == "descending") {
        return PlanetCellQueryOrder::Descending;
    }
    if (name == "ascending") {
        return PlanetCellQueryOrder::Ascending;
    }
    return std::nullopt;
}

[[nodiscard]] inline std::string_view planetCellQueryOrderName(PlanetCellQueryOrder order) noexcept {
    return order == PlanetCellQueryOrder::Ascending ? "ascending" : "descending";
}

[[nodiscard]] inline std::optional<PlanetCellVerticalFlowFilter> parsePlanetCellVerticalFlowFilter(
    std::string_view name) noexcept {
    if (name == "any") {
        return PlanetCellVerticalFlowFilter::Any;
    }
    if (name == "upwelling") {
        return PlanetCellVerticalFlowFilter::Upwelling;
    }
    if (name == "downwelling") {
        return PlanetCellVerticalFlowFilter::Downwelling;
    }
    return std::nullopt;
}

[[nodiscard]] inline std::string_view planetCellVerticalFlowFilterName(PlanetCellVerticalFlowFilter filter) noexcept {
    switch (filter) {
    case PlanetCellVerticalFlowFilter::Any:
        return "any";
    case PlanetCellVerticalFlowFilter::Upwelling:
        return "upwelling";
    case PlanetCellVerticalFlowFilter::Downwelling:
        return "downwelling";
    }
    return "any";
}

} // namespace derivean::application
