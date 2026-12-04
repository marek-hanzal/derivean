#include "tectonics/fn/ColumnLoad.hpp"

#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "tectonics/type/CrustState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

// Cloos (1993) Fig. 6 & Table 1 collisional-jam buoyancy balance against a mature
// oceanic plate (H_eq = 95 km, Stein & Stein 1992; h_bas = 7.1 km, White et al. 1992):
// juvenile arcs thinner than h_crit (~13.0 km today) scrape/accrete their felsic cover
// onto the overriding plate while their mafic basement subducts; thicker continental
// crust jams subduction cleanly without false-triggering on thin Archean lids.
double continentalJamThicknessM(double contrastK) {
    constexpr double RefOceanLidM = 95'000.0;
    constexpr double RefOceanBasaltM = 7'100.0;
    constexpr double RefOceanRootM = RefOceanLidM - RefOceanBasaltM;
    const double refThermalExcess = 0.5 * petrology::MantleDensity * petrology::LithosphereExpansion
        * std::max(0.0, contrastK) * (RefOceanRootM / RefOceanLidM) * RefOceanRootM;
    // Mass-conserving basalt -> eclogite densification: h_ecl = h_bas * (rho_bas / rho_ecl),
    // giving excess mass h_bas * rho_bas * (1 - rho_m / rho_ecl) (Cloos 1993 Fig. 6).
    const double refEclogiteExcess = RefOceanBasaltM * petrology::BasaltDensity
        * (1.0 - petrology::MantleDensity / petrology::ResidualDensity);
    return (refThermalExcess + refEclogiteExcess) / (petrology::MantleDensity - petrology::FelsicDensity);
}

double cratonShareAt(const CrustState& crust, std::size_t cell) {
    if (cell >= crust.cratonKeel.size()) return 0.0;
    return std::clamp(double(crust.cratonKeel[cell]), 0.0, 1.0);
}

double crustalRadiogenicProductionWm3(double radScale, double cratonShare) {
    // Jaupart & Mareschal (2015), Table 4 (credits/planet.md): bulk Archean cratonic shield
    // radiogenic heat production (0.42 uW/m³) vs non-cratonic continental crust (1.05 uW/m³).
    constexpr double ArcheanCratonRadiogenicWm3 = 0.42e-6;
    const double share = std::clamp(cratonShare, 0.0, 1.0);
    const double cratonRatio = ArcheanCratonRadiogenicWm3 / petrology::CrustalRadiogenicProductionWm3;
    return petrology::CrustalRadiogenicProductionWm3 * radScale * std::fma(share, cratonRatio - 1.0, 1.0);
}

double conductiveGeothermAt(double depthM, double lidM, double felsicM,
                            double surfaceK, double lidBaseK, double radProdWm3) {
    if (!(lidM > 0.0) || depthM >= lidM || !(lidBaseK > surfaceK)) return lidBaseK;
    if (!(depthM > 0.0)) return surfaceK;
    const double spanK = lidBaseK - surfaceK;
    if (!(felsicM > 0.0)) return std::fma(depthM / lidM, spanK, surfaceK);
    // Exact 1-D steady two-layer conduction (-k_f T'' = A on [0, h], -k_m T'' = 0 on [h, L];
    // Jaupart & Mareschal 2015, credits/planet.md) bounded above by the mantle adiabat lidBaseK.
    const double h = std::min(felsicM, lidM);
    const double rF = h / petrology::FelsicConductivity;
    const double rM = (lidM - h) / petrology::SilicateConductivity;
    const double rTot = rF + rM;
    const double radDeltaK = (radProdWm3 * h * h) / (2.0 * petrology::FelsicConductivity);
    if (depthM <= h) {
        const double qM = (spanK - radDeltaK) / rTot;
        const double t = surfaceK + (qM * depthM + radProdWm3 * (h * depthM - 0.5 * depthM * depthM)) / petrology::FelsicConductivity;
        return std::clamp(t, surfaceK, lidBaseK);
    }
    const double interfaceK = std::clamp(surfaceK + spanK * (rF / rTot) + radDeltaK * (rM / rTot),
                                         surfaceK, lidBaseK);
    const double share = (depthM - h) / (lidM - h);
    return std::fma(share, lidBaseK - interfaceK, interfaceK);
}

double crustalIsothermDepthM(double targetK, double lidM, double felsicM,
                             double surfaceK, double lidBaseK, double radProdWm3) {
    if (!(lidM > 0.0) || !(lidBaseK > surfaceK) || !(targetK > surfaceK)
        || !std::isfinite(felsicM) || !std::isfinite(radProdWm3)) return 0.0;
    if (targetK > lidBaseK) return lidM;
    const double h = std::min(std::max(0.0, felsicM), lidM);
    if (!(h > 0.0)) return lidM * std::clamp((targetK - surfaceK) / (lidBaseK - surfaceK), 0.0, 1.0);
    const double spanK = lidBaseK - surfaceK;
    const double rF = h / petrology::FelsicConductivity;
    const double rM = (lidM - h) / petrology::SilicateConductivity;
    const double rTot = rF + rM;
    const double radDeltaK = (radProdWm3 * h * h) / (2.0 * petrology::FelsicConductivity);
    const double qM = (spanK - radDeltaK) / rTot;
    const double b = qM + radProdWm3 * h;
    const double rhs = petrology::FelsicConductivity * (targetK - surfaceK);
    if (b > 0.0) {
        const double disc = b * b - 2.0 * radProdWm3 * rhs;
        if (disc >= 0.0) {
            const double z = (2.0 * rhs) / (b + std::sqrt(disc));
            if (z <= h) return std::max(0.0, z);
        }
    }
    const double interfaceK = std::clamp(surfaceK + spanK * (rF / rTot) + radDeltaK * (rM / rTot),
                                         surfaceK, lidBaseK);
    if (targetK <= interfaceK || interfaceK >= lidBaseK || lidM <= h) return h;
    const double share = std::clamp((targetK - interfaceK) / (lidBaseK - interfaceK), 0.0, 1.0);
    return std::fma(share, lidM - h, h);
}

double mantleRootDensityAnomalyKgM3(double meltDepletionPercent, double pressurePa) {
    if (!(meltDepletionPercent > 0.0)) return 0.0;
    // Schutt & Lesher (2006), §5.1 [20], credits/planet.md.
    // Divide by the fertile value at the same pressure to isolate chemistry from compressibility.
    const double pressure = std::clamp(pressurePa * 1.0e-9, 1.0, 7.0);
    const double meltPercent = std::min(35.0, meltDepletionPercent);
    const double fertile = 0.972 + pressure * (0.0479 + pressure *
                                  (-0.0221 + pressure * (0.00381 - 0.000221 * pressure)));
    return petrology::MantleDensity * meltPercent * (-2.80e-4 - 2.53e-5 * pressure) / fertile;
}

} // namespace derivean::tectonics
