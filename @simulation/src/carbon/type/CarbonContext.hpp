#pragma once

#include "carbon/type/CarbonState.hpp"
#include "grid/type/IcoGrid.hpp"
#include "hydrology/type/HydrologyState.hpp"
#include "isostasy/type/TopographyState.hpp"
#include "ocean/type/OceanState.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"
#include "weather/type/ClimateState.hpp"

namespace derivean::carbon {

struct CarbonView {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const tectonics::TectonicsState& tectonics;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    const weather::ClimateState& climate;
    const CarbonState& carbon;
    double co2Bar{};
    double oxygenBar{};
    double surfacePressurePa{};
    double boilingKelvin{};
    double mantlePotentialKelvin{};
    double equilibratingMeltKgM2{};
    double lithosphereM{};
    double landFlora{};
    double ridgeMagmaKm3Yr{};
    double felsicMaturity{};
    double initialBasalt{};
    double initialFelsic{};
    double vaporWaterM3{};
    bool magmaOceanClosed{};
};

struct CarbonContext {
    const grid::IcoGrid* grid{};
    const tectonics::CrustState& crust;
    const rheology::LidState& lid;
    const tectonics::TectonicsState& tectonics;
    const isostasy::TopographyState& topography;
    const ocean::OceanState& ocean;
    const hydrology::HydrologyState& hydrology;
    const weather::ClimateState& climate;
    CarbonState& carbon;
    double& co2Bar;
    double oxygenBar{};
    double& surfacePressurePa;
    double& boilingKelvin;
    double mantlePotentialKelvin{};
    double& equilibratingMeltKgM2;
    double lithosphereM{};
    double landFlora{};
    double ridgeMagmaKm3Yr{};
    double felsicMaturity{};
    double initialBasalt{};
    double initialFelsic{};
    double vaporWaterM3{};
    bool magmaOceanClosed{};

    CarbonView view() const {
        return {
            grid, crust, lid, tectonics, topography, ocean, hydrology, climate, carbon,
            co2Bar, oxygenBar, surfacePressurePa, boilingKelvin, mantlePotentialKelvin,
            equilibratingMeltKgM2, lithosphereM, landFlora, ridgeMagmaKm3Yr, felsicMaturity,
            initialBasalt, initialFelsic, vaporWaterM3, magmaOceanClosed,
        };
    }
};

} // namespace derivean::carbon
