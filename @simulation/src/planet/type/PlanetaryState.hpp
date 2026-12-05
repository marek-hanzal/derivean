#pragma once

namespace derivean::planet {

// Coupled physical and biogeochemical planetary state integrated forward from t = 0 RNG initial conditions
// (Walker et al. 1981; Zahnle et al. 2007; Korenaga 2013; Catling & Zahnle 2020) without hardcoded epoch dates.
struct PlanetaryState {
    double co2Bar{0.0004};                // bar of atmospheric CO2 column weight
    double oxygenBar{};                   // bar of atmospheric O2 column weight
    double mantlePotentialKelvin{1600.0}; // K, mantle adiabat reduced to the surface pressure
    double coreKelvin{5250.0};            // K, core temperature at the core-mantle boundary (Nimmo 2015)
    double innerCoreRadiusM{};            // m, crystallized solid Fe-Ni inner core radius (Barnes et al. 2020)
    double magneticFieldMicroT{};         // µT, surface geodynamo dipole intensity (Christensen & Aubert 2006)
    int magneticPolarity{1};              // +1 normal, -1 reversed geomagnetic dipole polarity (Driscoll & Bercovici 2014)
    double reversalFactor{0.0};           // 0..1 geomagnetic reversal/excursion intensity (attenuates dipole in window)
    double cmbHeatFlux{};                 // W/m², CMB heat flux into the mantle (per planet surface area)
    double equilibratingMeltKgM2{};       // kg/m² mantle melt in the last volatile partition
    bool magmaOceanClosed{};              // connected magma ocean has acquired a stiff boundary
    double heatPipeFlux{};                // W/m² released at the surface by cooling magmatic stocks
    double magmaExtractionFlux{};         // W/m² net mantle debit from melt transport and recycling
    double volcanicExtrusionKgM2s{};      // kg/(m² s) of new melt erupting at the surface
    double ridgeMagmaKm3Yr{};             // km³/yr passive spreading-ridge magma extraction
    double arcMagmaKm3Yr{};               // km³/yr hydrous subduction-arc magma extraction
    double plumeMagmaKm3Yr{};             // km³/yr active intraplate-plume magma extraction
    double mantleHeatFlux{0.05};          // W/m² total heat into the surface column
    double surfaceThermalResponse{};      // K surface response per K of local mantle contrast
    double surfacePressurePa{101325.0};   // Pa, dry gases and the uncondensed water column
    double boilingKelvin{373.0};          // K, liquid stability limit at surface pressure
    double bondAlbedo{0.30};              // planetary Bond albedo (0.10 magma ocean / 0.30 temperate Earth)
    double milankovitchForcing{1.0};      // exact Keplerian global annual-mean TOA factor (1 - e^2)^(-1/2) (Berger 1978)
    double milankovitch65NAnomalyWm2{};   // W/m², 65°N summer-solstice insolation anomaly
    bool snowballActive{false};           // global Snowball Earth ice-albedo glaciation active (Hoffman et al. 1998)
    double capCarbonatePulseM{0.0};       // m, global cap-carbonate thickness deposited at latest Snowball termination
    double lithosphereM{85000.0};         // m area-weighted conductive lid thickness
    double felsicMaturity{1.0};           // 0..1 cumulative felsic differentiation progress
    // Feedback from a future biosphere step. Abiotic evolution leaves these at zero.
    double marineBio{};                   // 0..1 marine photosynthetic productivity
    double landFlora{};                   // 0..1 terrestrial vegetation cover
    double pelagicChalk{};                // 0..1 biogenic carbonate production
    bool operator==(const PlanetaryState&) const = default;
};

} // namespace derivean::planet
