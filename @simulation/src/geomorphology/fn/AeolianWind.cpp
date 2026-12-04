#include "geomorphology/fn/AeolianWind.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "geomorphology/constant/Wind.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "material/definition/Sand.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "weather/constant/Weather.hpp"
#include "planet/fn/PlanetHeat.hpp"
#include "planet/fn/PlanetWater.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "ocean/fn/Marine.hpp"
#include "ocean/fn/Ocean.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace derivean::geomorphology {
namespace {

constexpr double PlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
constexpr double Bar = 1.0e5;

struct SandRequest {
    std::array<double, 6> width{};
    double share{};
    unsigned lastFace{};
};

double sandMassFlux(double speed, double airDensity, double grainDensity) {
    constexpr double GrainM = material::definition::Sand.grainSize;
    // Shao & Lu (2000), Eqs. 22 & 24, dry initiation stress; Martin & Kok (2017, Eq. 16;
    // 2018, Table 1) impact threshold ratio 0.84 and excess-stress law. See credits/aeolian.md.
    const double fluidStress = 0.0123 * (grainDensity * physics::Gravity * GrainM + 3.0e-4 / GrainM);
    constexpr double ImpactRatio = 0.84;
    const double impactStress = ImpactRatio * ImpactRatio * fluidStress;
    const double impactSpeed = std::sqrt(impactStress / airDensity);
    static const double frictionPerWind = 0.4 / core::exact::log(WindHeight / SandRoughness);

    // Reuse the annual wind model's half-deviation samples and gust scale.
    // The local resultant sets direction; resolve its along-wind gusts.
    constexpr int Reach = 6;
    static const auto weights = [] {
        std::array<double, 2 * Reach + 1> result{};
        double sum = 0.0;
        for (int j = -Reach; j <= Reach; ++j) {
            result[size_t(j + Reach)] = core::exact::exp(-0.125 * (j * j));
            sum += result[size_t(j + Reach)];
        }
        for (double& weight : result) weight /= sum;
        return result;
    }();
    double stress = 0.0;
    for (int j = -Reach; j <= Reach; ++j) {
        const double friction = std::max(0.0, speed + 0.5 * Gustiness * j) * frictionPerWind;
        const double applied = airDensity * friction * friction;
        if (applied > fluidStress) stress += (applied - impactStress) * weights[size_t(j + Reach)];
    }
    return (6.1 * impactSpeed / physics::Gravity) * stress; // kg per metre of front per second
}

} // namespace

AeolianWindStep transportSand(planet::Planet& planet, double years, bool annualClimate, core::Workers* workers,
                              std::span<tectonics::SurfaceExchange> exchange) {
    if (!(years > 0.0 && std::isfinite(years) && planet.state.surfacePressurePa > 0.0 &&
          std::isfinite(planet.state.surfacePressurePa)) || !planet.grid || planet.crust.sediment.empty())
        return {};
    const auto& grid = *planet.grid;
    const size_t count = size_t(grid.cells);
    if (!exchange.empty() && exchange.size() != count)
        throw std::invalid_argument("aeolian exchanges must have one entry per cell");
    if (planet.crust.sediment.size() != count || planet.topography.elevation.size() != count) return {};
    const bool hasBasaltSed = planet.crust.basaltSediment.size() == count;
    const double bare = 1.0 - std::clamp(planet.state.landFlora, 0.0, 1.0);
    if (bare <= 0.0) return {};

    bool anySediment = false;
    for (size_t i = 0; i < count; ++i) {
        if (planet.crust.sediment[i] > 0.0 || (hasBasaltSed && planet.crust.basaltSediment[i] > 0.0)) {
            anySediment = true;
            break;
        }
    }
    if (!anySediment) return {};

    // A dry interval can skip the annual climate. Resolve air density from
    // this bed even when no globe view has published the hydrostatic datum.
    if (!annualClimate) weather::updateAtmosphericDatum(planet, workers);
    const double datum = weather::weatherDatum(planet);
    const auto gas = radiation::airColumnGas({planet.state.co2Bar * Bar, planet.state.oxygenBar * Bar});
    const double vaporKgM2 = std::max(0.0, planet::vaporWaterVolume(planet) * physics::LiquidEquivalentDensity / PlanetArea);
    const double refKelvin = std::max(50.0, planet.climate.surfaceKelvin);
    const auto datumThermo = radiation::airPointThermodynamics(gas, planet.state.surfacePressurePa, refKelvin, vaporKgM2);
    const double envLapse = datumThermo.dryLapseKelvinPerM;
    const double tropopauseK = planet::planetTropopauseKelvin(planet);
    const double seconds = years * astronomy::JulianYear;
    const bool hasLakes = planet.hydrology.freshwaterLevel.size() == count;
    const bool hasMagma = planet.crust.magmaShare.size() == count;
    const bool hasTemp = annualClimate && planet.climate.temperature.size() == count;
    const bool hasRain = annualClimate && planet.climate.precipitation.size() == count;

    struct WindScratch {
        std::vector<SandRequest> requests;
        std::vector<double> arrivingFelsic;
        std::vector<double> arrivingBasalt;
    };
    static thread_local WindScratch tls;
    tls.requests.assign(count, SandRequest{});
    auto& requests = tls.requests;
    const auto plan = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            const double felsicSed = planet.crust.sediment[idx];
            const double basaltSed = hasBasaltSed ? planet.crust.basaltSediment[idx] : 0.0;
            const double totalSolid = felsicSed + basaltSed;
            if (!(totalSolid > 0.0) || tectonics::lithosphereDepthAt(planet.lid, planet.state.lithosphereM, idx) <= 0.0) continue;
            const double height = planet.topography.elevation[idx];
            if (ocean::marineLevelAt(planet.ocean, planet.topography.elevation, idx) > height || (hasLakes && planet.hydrology.freshwaterLevel[idx] > height)) continue;
            const float magma = hasMagma ? planet.crust.magmaShare[idx] : 0.0f;
            if (magma >= 0.35f) continue;
            const double exposed = std::clamp(1.0 - double(magma), 0.0, 1.0);
            if (exposed <= 0.0) continue;

            const double kelvin = hasTemp ? double(planet.climate.temperature[idx]) : planet.climate.surfaceKelvin;
            if (!(kelvin > 0.0 && std::isfinite(kelvin))) continue;
            const float rain = hasRain ? planet.climate.precipitation[idx] : 0.0f;
            const double dry = kelvin <= 273.15 && rain > 0.0f ? 0.0 : double(hydrology::aridityOf(rain, float(kelvin - 273.15)));
            if (dry <= 0.0) continue;

            const geometry::Vec3 wind = ocean::prevailingWind(grid.centre[idx], planet.mantle.omega);
            const double speed = length(wind);
            if (speed <= 0.0) continue;
            const double groundPa = radiation::groundPressureFromDatum(
                planet.state.surfacePressurePa, std::max(50.0, kelvin),
                datumThermo.gasConstantJkgK, envLapse, height - datum, tropopauseK);
            if (!(groundPa > 0.0 && std::isfinite(groundPa))) continue;
            const double localVapor = vaporKgM2 > 0.0
                ? std::min(vaporKgM2, radiation::airSaturationVaporKgM2(gas, groundPa, kelvin)) : 0.0;
            const double air = radiation::airDensityKgM3(gas, groundPa, kelvin, localVapor);
            if (!(air > 0.0 && std::isfinite(air))) continue;

            const double grains = (petrology::FelsicDensity * felsicSed + petrology::BasaltDensity * basaltSed) / totalSolid;
            const double flux = sandMassFlux(speed, air, grains);
            if (flux <= 0.0) continue;

            const geometry::Vec3 heading = wind * (1.0 / speed);
            auto& request = requests[idx];
            double width = 0.0;
            for (unsigned k = 0; k < grid.degree[idx]; ++k) {
                const auto& face = grid.edges[size_t(grid.cellEdges[idx][k])];
                const double outward = dot(heading, face.normal) * (face.left == i ? 1.0 : -1.0);
                if (outward <= 0.0) continue;
                const size_t next = size_t(grid.neighbors[idx][k]);
                if (tectonics::lithosphereDepthAt(planet.lid, planet.state.lithosphereM, next) <= 0.0 ||
                    (hasMagma && planet.crust.magmaShare[next] >= 0.35f)) continue;
                request.width[k] = face.length * outward;
                request.lastFace = k;
                width += request.width[k];
            }
            if (width <= 0.0) continue;

            const double massKg = felsicSed * petrology::FelsicDensity + basaltSed * petrology::BasaltDensity;
            const double dose = flux * width * seconds * dry / massKg;
            // Freeze the reference stock for this interval and exhaust the
            // exposed bare cover exponentially at that transport capacity.
            request.share = std::clamp((exposed * bare) * -core::exact::expm1(-dose), 0.0, 1.0);
            for (unsigned k = 0; k < grid.degree[idx]; ++k) request.width[k] /= width;
        }
    };
    if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, plan, 1024);
    else plan(0, grid.cells);

    auto& arrivingFelsic = tls.arrivingFelsic;
    auto& arrivingBasalt = tls.arrivingBasalt;
    bool allocated = false;
    bool moved = false;
    for (int i = 0; i < grid.cells; ++i) {
        const size_t idx = size_t(i);
        const auto& request = requests[idx];
        if (!(request.share > 0.0)) continue;
        if (!allocated) {
            arrivingFelsic.assign(count, 0.0);
            if (hasBasaltSed) arrivingBasalt.assign(count, 0.0);
            allocated = true;
        }
        const double reqFelsic = std::min(planet.crust.sediment[idx], planet.crust.sediment[idx] * request.share);
        const double reqBasalt = hasBasaltSed
            ? std::min(planet.crust.basaltSediment[idx], planet.crust.basaltSediment[idx] * request.share) : 0.0;
        if (!(reqFelsic > 0.0 || reqBasalt > 0.0)) continue;

        double remFelsic = reqFelsic;
        double remBasalt = reqBasalt;
        double sentFelsic = 0.0;
        double sentBasalt = 0.0;
        for (unsigned k = 0; k <= request.lastFace; ++k) {
            if (request.width[k] <= 0.0) continue;
            const double df = k == request.lastFace ? remFelsic : std::min(remFelsic, reqFelsic * request.width[k]);
            const double db = k == request.lastFace ? remBasalt : std::min(remBasalt, reqBasalt * request.width[k]);
            remFelsic -= df;
            remBasalt -= db;
            const size_t next = size_t(grid.neighbors[idx][k]);
            arrivingFelsic[next] += df;
            if (hasBasaltSed) arrivingBasalt[next] += db;
            sentFelsic += df;
            sentBasalt += db;
        }
        const double priorF = planet.crust.sediment[idx];
        const double priorB = hasBasaltSed ? planet.crust.basaltSediment[idx] : 0.0;
        planet.crust.sediment[idx] = std::max(0.0, planet.crust.sediment[idx] - sentFelsic);
        if (hasBasaltSed) planet.crust.basaltSediment[idx] = std::max(0.0, planet.crust.basaltSediment[idx] - sentBasalt);
        if (!exchange.empty()) {
            exchange[idx].removedM3[2] += priorF - planet.crust.sediment[idx];
            if (hasBasaltSed) exchange[idx].removedM3[3] += priorB - planet.crust.basaltSediment[idx];
        }
        moved = true;
    }
    if (!moved) return {};

    // Arrivals join the bed only after all donors have paid, so a wet
    // receiver traps incoming sand without re-donating in the same step.
    for (size_t i = 0; i < count; ++i) {
        const double priorF = planet.crust.sediment[i];
        const double priorB = hasBasaltSed ? planet.crust.basaltSediment[i] : 0.0;
        planet.crust.sediment[i] += arrivingFelsic[i];
        if (hasBasaltSed) planet.crust.basaltSediment[i] += arrivingBasalt[i];
        if (!exchange.empty()) {
            exchange[i].depositedM3[0] += planet.crust.sediment[i] - priorF;
            if (hasBasaltSed) exchange[i].depositedM3[1] += planet.crust.basaltSediment[i] - priorB;
        }
    }
    return {true};
}

} // namespace derivean::geomorphology
