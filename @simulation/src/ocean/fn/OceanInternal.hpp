#pragma once

#include "geometry/type/Vec3.hpp"
#include "ocean/fn/Ocean.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }

namespace derivean::ocean {

inline constexpr double StommelBoundaryWidthM = 100'000.0; // m, Stommel (1948) / Vallis (2017) §19.1 western boundary layer width L_S
inline constexpr double VerticalEddyViscosity = 0.01;      // m²/s, upper-ocean vertical eddy viscosity A_z (Ekman 1905; Gill 1982 §9.3)
inline constexpr double DragSaturationWindMs = 33.0;       // m/s, Category-1 hurricane drag saturation speed (Powell et al. 2003)
inline constexpr double ThermoclineDepth = 600.0;          // m, main pycnocline depth H (Pedlosky 1996)
inline constexpr double SurfaceModeGain = 5.5;             // 1st-baroclinic-mode surface intensification over 600 m pycnocline
inline constexpr double MixedDepth = OceanMixedLayerDepthM; // m, surface mixed-layer depth for upwelling & hydrothermal heat exchange
inline constexpr double MinMixedDepthM = 1.0;               // m, shallow-water thermal capacity floor to avoid shoreline singularity
inline constexpr double LiquidWaterHeatCapacityJkgK = 4184.0; // J/(kg·K), UNESCO (1981)
// Lister (1974), Geophys. J. R. Astron. Soc. 39(3), §5–6: hydrothermal cracking-front heat flux
// Q = ρ_b (c_b ΔT + L_b) v_c for seawater quenching submarine basaltic lava (v_c = 2e-6 m/s -> 9280 W/m²,
// matching Hardee 1980 water-quenched basaltic lava flux ~10 kW/m²).
inline constexpr double HydrothermalLavaFluxWm2 = 2900.0 * (1200.0 * 1000.0 + 4.0e5) * 2.0e-6;
inline constexpr double LavaQuenchSkinM = 10.0;            // m, active hydrothermal quench crust thickness (Hardee 1980, Fig. 2)
inline constexpr double DeepTemp = 275.5;                  // K, abyssal cold water temperature (~2.3 °C)
inline constexpr double FreezeTemp = 271.35;               // K, seawater freezing point (~-1.8 °C)
inline constexpr double TeosRefDensityKgM3 = 1027.0;       // kg/m³, IOC/SCOR/IAPSO (2010) TEOS-10 reference at 10 °C, 35 kg/m³
inline constexpr double TeosRefTempK = 283.15;             // K (10 °C), TEOS-10 linearization anchor
inline constexpr double TeosRefSalinityKgM3 = 35.0;        // kg/m³, TEOS-10 linearization anchor
inline constexpr double AlphaT = 1.67e-4;                  // 1/K, TEOS-10 thermal expansion at 10 °C, 35 kg/m³
inline constexpr double BetaS = 7.6e-4;                    // m³/kg, TEOS-10 haline contraction at 10 °C, 35 kg/m³
inline constexpr double SeaIceEffectiveDepthM = 3.6;       // m, seasonal sea-ice brine rejection equivalent depth (Notz & Worster 2009)
inline constexpr double SeaIceSaltRetention = 0.15;        // retained brine fraction in sea ice (Notz & Worster 2009)
inline constexpr double PolarHaloclineDepthM = 20.0;       // m, polar freshwater halocline lid depth (Rahmstorf 2002)
inline constexpr double FreshwaterResidenceSec = 2.0 * 365.25 * 86400.0; // s, polar halocline freshwater residence time
inline constexpr double RefOverturnVelocityMs = 1.0e-7;    // m/s, global mean abyssal ventilation speed (~36 Sv / 3.6e14 m²)
inline constexpr double BlackShaleMaxRateMYr = 1.5e-5;     // m/yr (15 m/Myr), OAE pelagic black shale accumulation (Jenkyns 2010)
inline constexpr double ThermalRelaxSec = 110.0 * 86400.0; // bulk air-sea heat damping (~35 W/m²/K over upper layer)
inline constexpr double SalinityRelaxSec = 180.0 * 86400.0; // E-P freshwater restoring timescale

inline constexpr double EddyLateralDiffusivity = 2500.0; // m²/s mesoscale eddy lateral diffusivity

struct MarineCell {
    double depth{};
    int32_t basin{-1};
    std::array<int32_t, 6> across; // dry/sill face indexes the zero sentinel grid.cells
    std::array<int32_t, 6> psiIdx; // streamfunction slot: wet cell [0..n), ref land n, or island [n+1..)
    std::array<uint8_t, 6> openFaces;
    uint8_t openCount{};
};

struct SweepRow {
    std::array<double, 6> cij{};
    std::array<double, 6> sij{};
    double tBaseRhs{};
    double tBaseDiag{};
    double sBaseRhs{};
    double sInvDiag{};
};

struct OceanWorkspace {
    std::vector<MarineCell> cells;
    std::vector<int32_t> wet;
    std::vector<std::vector<int32_t>> basinWet;
    std::vector<double> heads;
    std::vector<int32_t> frontier;
    std::vector<int32_t> dryComp;
    std::vector<int32_t> dryCompSize;
    int32_t basinCount{};
    int32_t dryCompCount{};
    bool hasPriorSal{false};

    std::vector<geometry::Vec3> tau, ekman, eastDir, northDir;
    std::vector<double> cosLatV, sinLatV, curlRhs;
    std::vector<double> psi, gyreDiagonal;
    std::vector<std::array<double, 6>> gyreNeighbor;
    std::vector<double> sst, sal, priorSst, priorSal, priorSaltMassKg, priorDissolvedKg, priorEvaporiteKg, priorSalEff;
    std::vector<double> eqSst, targetSal, baseTargetSal, tUnclamped, lavaPlumeHeat;
    std::vector<double> rawSaltMassKg, rawPrevDepthM, freshwaterFluxMs;
    std::vector<double> bSalArea, bSalSum, basinTargetSal, basinPriorSalt, basinPriorDissolved, basinTargetDissolved, basinSalLo, basinSalHi, basinDeepTemp;
    std::vector<double> basinOverturnPsiM3S, overturnEdgeFluxM3S, mocUpwellM3S, mocDownwellM3S;
    std::vector<double> mocPhi, mocPsi, pcgR, pcgZ, pcgP, pcgAp, pcgInvDiag, pcgRhs;
    std::vector<int32_t> cellToLocal;
    std::vector<geometry::Vec3> overturnVel;
    std::vector<double> ice, iceCool;
    std::vector<SweepRow> sweepRows;
};

struct OceanBiCGSTABResult {
    bool converged{true};
    int iterations{};
    double relResidual{};
};

struct OceanLinearOp {
    int32_t dim{};
    const std::vector<double>* invDiag{};
    void (*applyFn)(const void* ctx, const std::vector<double>& x, std::vector<double>& out, core::Workers* workers){};
    const void* ctx{};
};

struct BasinOverturnSummary {
    double bArea{};
    double rhoBar{TeosRefDensityKgM3};
    double rhoSinkRef{TeosRefDensityKgM3};
    std::array<double, 2> polarExcess{};
    std::array<double, 2> psiHem{};
    double psiTotal{};
};

struct CellRedoxState {
    double ventilation{};  // 0..1 deep-ocean oxygen ventilation (Demaison & Moore 1980)
    double anoxia{};       // 0..1 deep seafloor anoxia index (Jenkyns 2010)
    double productivity{}; // normalized surface export productivity factor
};

OceanWorkspace& oceanWorkspace();
OceanBiCGSTABResult solveOceanBiCGSTAB(const OceanLinearOp& op, const std::vector<double>& rhs,
                                       std::vector<double>& x, core::Workers* workers);
void sanitizeBlackShaleField(OceanState& ocean, size_t n);
void prepareMarineBasins(const grid::IcoGrid& grid, std::span<const float> elevation, const OceanState& ocean,
                         std::span<const double> freshwaterLevel, OceanWorkspace& ws);
void prepareOcean(const OceanSolveInput& input, OceanWorkspace& ws);
void solveBasinGyres(const OceanSolveInput& input, OceanWorkspace& ws, double omega, double rStommel,
                     double rhoWater, core::Workers* workers);
void solveOceanGyres(const OceanSolveInput& input, OceanWorkspace& ws, std::span<const geometry::Vec3> surfaceWind,
                     double omega, double rhoAir, double rhoWater, core::Workers* workers);
void initializePriorSaltMass(const OceanSolveInput& input, OceanWorkspace& ws,
                             bool hadPriorSalArray, bool hadSaltMassArray, bool hadPrevDepthArray);
void prepareBasinSalinityBudgets(const grid::IcoGrid& grid, OceanWorkspace& ws, double meanSal,
                                 double surfaceKelvin, double maxSst, bool finiteSalt, double ledgerSaltKg = -1.0);
void closeBasinSalinityMass(const grid::IcoGrid& grid, OceanWorkspace& ws, size_t basin,
                            double targetSalt, double sLo, double sHi);
void computeFreshwaterRunoffMs(const grid::IcoGrid& grid, std::span<const double> riverRunoffM3Yr,
                               std::span<const double> ablationMeltM3Yr, OceanWorkspace& ws);
void updateBasinTargetSalinity(const grid::IcoGrid& grid, OceanWorkspace& ws, size_t basin, bool finiteSalt);
BasinOverturnSummary evaluateBasinOverturning(const grid::IcoGrid& grid, const OceanWorkspace& ws,
                                              size_t basin, double omega);
void solveBasinOverturningFlow(const grid::IcoGrid& grid, OceanWorkspace& ws, size_t basin, double omega, bool blendPrev);
double redoxOxygenRatio(radiation::DryGasColumn dryGases);
CellRedoxState evaluateCellRedox(double depthM, double sstK, double salKgM3, double iceFrac,
                                 double upwellingMs, double localDownwellMs,
                                 double sBasin, double o2Ratio, double o2SolDeep, double respDemand);
void finalizeOceanDiagnosticsAndRedox(const OceanSolveInput& input, OceanWorkspace& ws);
void solveOceanThermalSalt(const OceanSolveInput& input, OceanWorkspace& ws, double meanSal, double rhoWater,
                           core::Workers* workers);

} // namespace derivean::ocean
