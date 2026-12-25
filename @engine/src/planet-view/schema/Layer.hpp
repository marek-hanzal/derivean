#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"

#include <cstdint>

namespace derivean::engine::planetView {

enum class Layer : std::uint8_t {
    natural = 0,
    temperature = 1,
    iron = 2,
    pressure = 3,
    density = 4,
    liquid = 5,
    gravity = 6,
    elevation = 7,
    crustalMotion = 8,
    crustalStrain = 9,
    heatFlux = 10,
    lowerCrustBasalt = 11,
    upperCrustFelsic = 12,
    thermalLithosphere = 13,
    plasticDamage = 14,
    cratonicKeel = 15,
    slabPull = 16,
    mantleFlow = 17,
    waterDepth = 18,
    seaIce = 19,
    precipitation = 20,
    aridity = 21,
    sedimentCover = 22,
    volcanicEdifices = 23,
    glacialErosion = 24,
    soilThickness = 25,
    vegetationBiomass = 26,
    biogenicCarbonate = 27,
};

[[nodiscard]] constexpr camera::OrbitalDiagnosticOverlayMode toOverlayMode(Layer layer) noexcept {
    switch (layer) {
    case Layer::natural:
        return camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
    case Layer::temperature:
        return camera::OrbitalDiagnosticOverlayMode::Temperature;
    case Layer::iron:
        return camera::OrbitalDiagnosticOverlayMode::IronFraction;
    case Layer::pressure:
        return camera::OrbitalDiagnosticOverlayMode::Pressure;
    case Layer::density:
        return camera::OrbitalDiagnosticOverlayMode::Density;
    case Layer::liquid:
        return camera::OrbitalDiagnosticOverlayMode::LiquidFraction;
    case Layer::gravity:
        return camera::OrbitalDiagnosticOverlayMode::Gravity;
    case Layer::elevation:
        return camera::OrbitalDiagnosticOverlayMode::Elevation;
    case Layer::crustalMotion:
        return camera::OrbitalDiagnosticOverlayMode::CrustalMotion;
    case Layer::crustalStrain:
        return camera::OrbitalDiagnosticOverlayMode::CrustalStrain;
    case Layer::heatFlux:
        return camera::OrbitalDiagnosticOverlayMode::HeatFlux;
    case Layer::lowerCrustBasalt:
        return camera::OrbitalDiagnosticOverlayMode::LowerCrustBasalt;
    case Layer::upperCrustFelsic:
        return camera::OrbitalDiagnosticOverlayMode::UpperCrustFelsic;
    case Layer::thermalLithosphere:
        return camera::OrbitalDiagnosticOverlayMode::ThermalLithosphere;
    case Layer::plasticDamage:
        return camera::OrbitalDiagnosticOverlayMode::PlasticDamage;
    case Layer::cratonicKeel:
        return camera::OrbitalDiagnosticOverlayMode::CratonicKeel;
    case Layer::slabPull:
        return camera::OrbitalDiagnosticOverlayMode::SlabPull;
    case Layer::mantleFlow:
        return camera::OrbitalDiagnosticOverlayMode::MantleFlow;
    case Layer::waterDepth:
        return camera::OrbitalDiagnosticOverlayMode::WaterDepth;
    case Layer::seaIce:
        return camera::OrbitalDiagnosticOverlayMode::SeaIce;
    case Layer::precipitation:
        return camera::OrbitalDiagnosticOverlayMode::Precipitation;
    case Layer::aridity:
        return camera::OrbitalDiagnosticOverlayMode::Aridity;
    case Layer::sedimentCover:
        return camera::OrbitalDiagnosticOverlayMode::SedimentCover;
    case Layer::volcanicEdifices:
        return camera::OrbitalDiagnosticOverlayMode::VolcanicEdifices;
    case Layer::glacialErosion:
        return camera::OrbitalDiagnosticOverlayMode::GlacialErosion;
    case Layer::soilThickness:
        return camera::OrbitalDiagnosticOverlayMode::SoilThickness;
    case Layer::vegetationBiomass:
        return camera::OrbitalDiagnosticOverlayMode::VegetationBiomass;
    case Layer::biogenicCarbonate:
        return camera::OrbitalDiagnosticOverlayMode::BiogenicCarbonate;
    }
    return camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
}

} // namespace derivean::engine::planetView
