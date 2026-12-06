#include "tectonics/fn/GeologicalMemory.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/fn/SedimentCompaction.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::tectonics {
namespace {

constexpr double HalfPi = 0.5 * std::numbers::pi;
constexpr double DiagenesisTimeScaleYears = 80.0e6;

void compactionParamsFor(StratigraphicLithology lith, double& phi0, double& zScaleM, double& grainRho) {
    // Athy (1930) & Sclater & Christie (1980, Table 2a) lithology compaction parameters.
    switch (lith) {
    case StratigraphicLithology::Sandstone:
    case StratigraphicLithology::Conglomerate:
        phi0 = petrology::SandstoneSurfacePorosity;
        zScaleM = petrology::SandstoneCompactionScaleM;
        grainRho = 2650.0;
        return;
    case StratigraphicLithology::Limestone:
        phi0 = 0.45;
        zScaleM = 1000.0 / 0.45;
        grainRho = 2710.0;
        return;
    case StratigraphicLithology::Evaporite:
        phi0 = 0.08;
        zScaleM = 1500.0;
        grainRho = 2160.0;
        return;
    case StratigraphicLithology::VolcanicBasalt:
        phi0 = 0.12;
        zScaleM = 2000.0;
        grainRho = petrology::BasaltDensity;
        return;
    case StratigraphicLithology::VolcanicFelsic:
        phi0 = 0.18;
        zScaleM = 2000.0;
        grainRho = 2600.0;
        return;
    case StratigraphicLithology::Hornfels:
    case StratigraphicLithology::Metamorphic:
        phi0 = 0.02;
        zScaleM = 4000.0;
        grainRho = 2750.0;
        return;
    case StratigraphicLithology::Mudstone:
        break;
    }
    phi0 = petrology::ShalySandstoneSurfacePorosity;
    zScaleM = petrology::ShalySandstoneCompactionScaleM;
    grainRho = 2720.0;
}

} // namespace

float lithologyCompetence(StratigraphicLithology lithology, float cementation, float peakTempK,
                          float intrusivePulseTempK) {
    const double cem = std::clamp(double(cementation), 0.0, 1.0);
    double base = 0.24 + 0.22 * cem;
    switch (lithology) {
    case StratigraphicLithology::Mudstone:
        base = peakTempK >= 673.0f ? 0.65 : (0.22 + 0.22 * cem);
        break;
    case StratigraphicLithology::Evaporite:
        base = 0.16 + 0.14 * cem;
        break;
    case StratigraphicLithology::Limestone:
        base = peakTempK >= 773.0f ? 0.82 : (0.50 + 0.24 * cem);
        break;
    case StratigraphicLithology::Sandstone:
        base = peakTempK >= 723.0f ? 0.94 : (0.60 + 0.26 * cem);
        break;
    case StratigraphicLithology::Conglomerate:
        base = 0.56 + 0.24 * cem;
        break;
    case StratigraphicLithology::VolcanicBasalt:
        base = 0.84 + 0.10 * cem;
        break;
    case StratigraphicLithology::VolcanicFelsic:
        base = 0.76 + 0.12 * cem;
        break;
    case StratigraphicLithology::Hornfels:
        base = 0.90;
        break;
    case StratigraphicLithology::Metamorphic:
        base = 0.88;
        break;
    }
    if (intrusivePulseTempK >= 773.0f) {
        const double bake = std::clamp((double(intrusivePulseTempK) - 773.0) / 300.0, 0.0, 1.0);
        base = std::max(base, 0.78 + 0.14 * bake);
    }
    return float(std::clamp(base, 0.05, 0.98));
}

void applyHydrothermalIntrusivePulse(CellFabric& cell, double pulseTempK, double alterationStrength,
                                     double ageYears, double affectedDepthM, bool fromBase) {
    if (cell.strataCount == 0 || !(affectedDepthM > 0.0)) return;
    const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));
    const double altClamped = std::clamp(alterationStrength, 0.0, 1.0);
    double distM = 0.0;
    for (uint8_t step = 0; step < n; ++step) {
        const std::size_t idx = fromBase ? std::size_t(step) : std::size_t(n - 1 - step);
        auto& u = cell.strata[idx];
        const double midDist = distM + 0.5 * std::max(0.0, double(u.thicknessM));
        if (distM < affectedDepthM) {
            const double atten = std::clamp(1.0 - midDist / std::max(1.0, affectedDepthM), 0.15, 1.0);
            const double effTempK = 288.0 + atten * std::max(0.0, pulseTempK - 288.0);
            u.intrusivePulseTempK = std::max(u.intrusivePulseTempK, float(effTempK));
            u.peakTempK = std::max(u.peakTempK, float(effTempK));
            u.intrusivePulseAgeYears = float(ageYears);
            u.hydrothermalAlteration = float(std::clamp(
                double(u.hydrothermalAlteration) + altClamped * atten * (1.0 - double(u.hydrothermalAlteration)),
                0.0, 1.0));
            if (effTempK >= 773.0) {
                u.cementation = float(std::max(double(u.cementation), 0.85));
                u.competence = lithologyCompetence(u.lithology, u.cementation, u.peakTempK, u.intrusivePulseTempK);
            }
            cell.peakTempK = std::max(cell.peakTempK, float(effTempK));
        }
        distM += std::max(0.0, double(u.thicknessM));
    }
}

void updateStratigraphicBurialAndDiagenesis(CellFabric& cell, double surfaceTempK, double geothermKPerM,
                                            double surfacePressurePa, double tectonicTiltRad,
                                            geometry::Vec3 tiltStrike, double dtYears,
                                            double poreSaturation, double recordedPoreWaterM) {
    const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));
    if (n == 0) return;
    const double safeTs = std::max(150.0, surfaceTempK);
    const double safeGrad = std::clamp(geothermKPerM, 0.005, 0.15);
    const double safeP0 = std::max(0.0, surfacePressurePa);
    const double diagStep = dtYears > 0.0 ? -core::exact::expm1(-dtYears / DiagenesisTimeScaleYears) : 0.0;

    double totalStrataSolidM = 0.0;
    for (uint8_t i = 0; i < n; ++i) totalStrataSolidM += std::max(0.0, double(cell.strata[i].thicknessM));
    const double extraOverburdenM = std::max(0.0, double(cell.currentBurialM) - totalStrataSolidM);

    // Pass 1: Sclater & Christie (1980) exact top-down irreversible layer compaction to compute
    // each unit's geometric thickness and pore capacity before allocating recorded pore water.
    std::array<double, MaxStratigraphicUnits> layerGrainRho{};
    std::array<double, MaxStratigraphicUnits> layerGeomM{};
    std::array<double, MaxStratigraphicUnits> layerPoreM{};
    double overburdenM = extraOverburdenM;
    double totalPoreCapM = 0.0;
    for (int i = int(n) - 1; i >= 0; --i) {
        const std::size_t idx = std::size_t(i);
        auto& u = cell.strata[idx];
        const double hSolid = std::max(0.0, double(u.thicknessM));
        double phi0 = 0.5, zScaleM = 2500.0, grainRho = 2680.0;
        compactionParamsFor(u.lithology, phi0, zScaleM, grainRho);
        const double phiTop = petrology::sedimentPorosityAtDepth(overburdenM, phi0, zScaleM);
        const auto eqComp = hSolid > 0.0
            ? petrology::compactSedimentColumn(hSolid, {phiTop, zScaleM, grainRho}, 0.0)
            : petrology::CompactedSediment{};
        const double eqPhi = hSolid > 0.0 ? eqComp.meanPorosity : phiTop;
        const double phi = std::min(std::clamp(double(u.porosity), 0.0, 0.95), eqPhi);
        u.porosity = float(phi);
        const double hGeom = hSolid / std::max(0.05, 1.0 - phi);
        const double hPore = std::max(0.0, hGeom - hSolid);
        layerGrainRho[idx] = grainRho;
        layerGeomM[idx] = hGeom;
        layerPoreM[idx] = hPore;
        overburdenM += hGeom;
        totalPoreCapM += hPore;
    }

    const double effSat = recordedPoreWaterM >= 0.0
        ? (totalPoreCapM > 0.0 ? std::clamp(recordedPoreWaterM / totalPoreCapM, 0.0, 1.0) : 0.0)
        : std::clamp(poreSaturation, 0.0, 1.0);
    const double poreFluidRho = effSat * physics::LiquidEquivalentDensity;

    // Pass 2: integrate conserved grain + allocated pore-water overburden stress, T, and diagenesis.
    overburdenM = extraOverburdenM;
    double overburdenLoadPa = safeP0 + petrology::FelsicDensity * physics::Gravity * extraOverburdenM;
    for (int i = int(n) - 1; i >= 0; --i) {
        const std::size_t idx = std::size_t(i);
        auto& u = cell.strata[idx];
        const double hSolid = std::max(0.0, double(u.thicknessM));
        const double hGeom = layerGeomM[idx];
        const double hPore = layerPoreM[idx];
        const double layerLoadPa = physics::Gravity * (hSolid * layerGrainRho[idx] + hPore * poreFluidRho);
        const double zMid = overburdenM + 0.5 * hGeom;
        const double pMid = overburdenLoadPa + 0.5 * layerLoadPa;
        const double tMid = safeTs + safeGrad * zMid;
        u.peakPressurePa = std::max(u.peakPressurePa, float(pMid));
        u.peakTempK = std::max(u.peakTempK, float(tMid));
        const double targetCem = std::clamp((zMid / 4000.0) * 0.65 + std::max(0.0, tMid - 330.0) / 400.0, 0.15, 0.95);
        u.cementation = float(std::clamp(double(u.cementation) + diagStep * std::max(0.0, targetCem - double(u.cementation)), 0.0, 1.0));
        u.competence = lithologyCompetence(u.lithology, u.cementation, u.peakTempK, u.intrusivePulseTempK);
        if (tectonicTiltRad > 0.0) {
            u.beddingDipRad = float(std::clamp(double(u.beddingDipRad) + tectonicTiltRad, 0.0, HalfPi));
            if (length(tiltStrike) > 0.5) u.beddingStrike = normalized(tiltStrike);
        }
        overburdenM += hGeom;
        overburdenLoadPa += layerLoadPa;
    }
}

float surfaceCompetenceOf(const CellFabric& cell) {
    if (cell.strataCount == 0) return 0.75f;
    return cell.strata[std::min<std::size_t>(cell.strataCount - 1, MaxStratigraphicUnits - 1)].competence;
}

float maxCompetenceContrastOf(const CellFabric& cell) {
    const uint8_t n = std::min<uint8_t>(cell.strataCount, uint8_t(MaxStratigraphicUnits));
    if (n < 2) return 0.0f;
    float best = 0.0f;
    for (uint8_t i = 0; i + 1 < n; ++i)
        best = std::max(best, std::abs(cell.strata[i + 1].competence - cell.strata[i].competence));
    return best;
}

} // namespace derivean::tectonics
