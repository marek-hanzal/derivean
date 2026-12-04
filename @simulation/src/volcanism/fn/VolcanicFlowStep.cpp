#include "volcanism/fn/VolcanicFlowStep.hpp"

#include "core/fn/Exact.hpp"
#include "petrology/constant/VolcanicRheology.hpp"
#include "petrology/fn/MagmaComposition.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::volcanism {
namespace {

constexpr double Gravity = 9.81;
constexpr double DenseRock = 2600.0;
constexpr double LavaCellTraceM3 = 0.10;
constexpr double CurrentCellTraceM3 = 12.0; // a sub-millimetre-to-millimetre mixed tail joins local fallout
constexpr std::array<std::array<int, 2>, 8> Directions{{{1, 0}, {0, 1}, {-1, 0}, {0, -1},
                                                        {1, 1}, {-1, 1}, {-1, -1}, {1, -1}}};

VolcanicFlowGround groundAt(VolcanicFlowRegion& region, uint32_t cell, const VolcanicGroundSampler& sampler) {
    const auto [it, fresh] = region.ground.try_emplace(cell);
    if (fresh) it->second = sampler(cell);
    return it->second;
}

double solidAltitude(VolcanicFlowGround floor, const VolcanicDepositCell& deposit) {
    return floor.altitudeM + deposit.lavaM + deposit.pyroclastM - deposit.iceMeltM;
}

double lavaSpeed(double slope, double thickness, double kelvin, double silica) {
    // Hulme (1974) and Harris & Rowland (2001), credits/volcanism.md. Basal stress is
    // ρ g h sin α. Cooling increases viscosity and the yield threshold of the plug.
    if (slope <= 0.0) return 0.0;
    const double polymerized = std::clamp((silica - 0.49) / 0.17, 0.0, 1.0);
    const double yieldHot = std::lerp(double(petrology::BasaltLava.yieldHot), double(petrology::AndesiteLava.yieldHot), polymerized);
    const double yieldCold = std::lerp(double(petrology::BasaltLava.yieldCold), double(petrology::AndesiteLava.yieldCold), polymerized);
    const double solidus = volcanicLavaSolidus(silica);
    const double crystal = std::clamp((solidus + 145.0 - kelvin) / 145.0, 0.0, 1.0);
    const double ratio = std::lerp(yieldHot, yieldCold, crystal * crystal) / (thickness * slope);
    if (ratio >= 1.0) return 0.0;
    const double viscosity = 280.0 * core::exact::exp(3.1 * polymerized + 3.0 * crystal);
    const double speed = DenseRock * Gravity * thickness * thickness * slope / (3.0 * viscosity);
    return std::min(4.0, speed * (1.0 - ratio) * (1.0 - ratio) * (1.0 + 0.5 * ratio));
}

struct Flux {
    uint32_t cell{};
    double weight{}, headM{}, velocityX{}, velocityZ{};
    bool outside{};
};

void settle(VolcanicFlowRegion& region, VolcanicDepositRegion& deposits, VolcanicFlowKind kind, uint32_t cell,
            const VolcanicMobile& load, double volume, bool wet, VolcanicFlowEdits& edits) {
    if (!(volume > 0.0)) return;
    auto& deposit = editVolcanicDepositCell(deposits, cell);
    deposit.lastLayerSeconds = edits.timeSeconds;
    if (kind == VolcanicFlowKind::Lava) {
        const double thickness = volcanicMobileHeight(kind, volume);
        deposit.lavaSilicaMassFraction = float(std::lerp(double(deposit.lavaSilicaMassFraction), load.silicaMassFraction,
                                                         thickness / (deposit.lavaM + thickness)));
        deposit.lavaM += float(thickness);
        deposit.lavaMaterial = volcanicLavaMaterial(deposit.lavaSilicaMassFraction, wet);
        deposit.surfaceMaterial = deposit.lavaMaterial;
        if (!wet && load.kelvin > 720.0) mixVolcanicMobile(region.cooling[cell], load, volume, true);
    } else {
        deposit.pyroclastM += float(volcanicMobileHeight(kind, volume));
        deposit.pyroclastMaterial = !wet && load.kelvin > 860.0 && deposit.pyroclastM >= petrology::WeldDepth
            ? material::Material::Ignimbrite : material::Material::LapilliTuff;
        deposit.surfaceMaterial = deposit.pyroclastMaterial;
    }
    edits.touch(cell);
}

} // namespace

material::Material volcanicLavaMaterial(double silicaMassFraction, bool quenched) {
    if (quenched) return material::Material::Hyaloclastite;
    return petrology::volcanicRock(silicaMassFraction);
}

VolcanicFlowBalance stepVolcanicMedium(VolcanicFlowRegion& region, VolcanicDepositRegion& deposits,
                                       VolcanicFlowKind kind, double dt, const VolcanicGroundSampler& sampleGround,
                                       VolcanicFlowEdits& edits, const VolcanicExternalHeight& externalGround) {
    const bool lava = kind == VolcanicFlowKind::Lava;
    auto& old = region.mobile[size_t(kind)];
    std::map<uint32_t, VolcanicMobile> next;
    struct Resting { uint32_t cell{}; VolcanicMobile load; double volume{}; bool wet{}; };
    std::vector<Resting> resting;
    VolcanicFlowBalance balance;
    const double drag = core::exact::exp(-dt / 105.0);
    for (const auto& [cell, incoming] : old) {
        auto load = incoming;
        const auto [x, z] = volcanicFlowCoordinates(cell);
        const auto floor = groundAt(region, cell, sampleGround);
        const auto deposit = volcanicDepositCell(deposits, cell);
        const double externalM = externalGround ? externalGround(cell) : 0.0;
        const double solid = solidAltitude(floor, deposit) + externalM;
        const bool wet = floor.waterM > solid + 0.05;
        const double thickness = volcanicHydraulicDepth(kind, load.volumeM3);
        if (lava) {
            const double oldLava = region.cooling.contains(cell) ? 0.0 : deposit.lavaM;
            coolVolcanicBody(load, region, deposits, edits, cell, thickness, floor.waterM - solid,
                             oldLava + deposit.pyroclastM + externalM, dt);
        } else {
            load.headM *= wet ? drag * 0.25 : drag;
            load.kelvin = std::lerp(load.kelvin, 288.0, 1.0 - core::exact::exp(-dt / (wet ? 18.0 : 2100.0)));
            load.surfaceKelvin = load.baseKelvin = load.kelvin;
        }
        const bool frozen = lava && load.kelvin <= volcanicLavaSolidus(load.silicaMassFraction);
        if (frozen || load.volumeM3 <= (lava ? LavaCellTraceM3 : CurrentCellTraceM3)) {
            resting.push_back({cell, load, load.volumeM3, wet});
            balance.settledM3 += load.volumeM3;
            continue;
        }

        const double surface = solid + thickness;
        const double oldSpeed = std::sqrt(load.velocityX * load.velocityX + load.velocityZ * load.velocityZ);
        std::array<Flux, Directions.size()> out{};
        double sum = 0.0, greatest = 0.0;
        for (size_t i = 0; i < Directions.size(); ++i) {
            const auto [dx, dz] = Directions[i];
            const double reach = dx != 0 && dz != 0 ? 1.414213562373095 : 1.0;
            const double distance = VolcanicFlowCellM * reach;
            const bool outside = !volcanicFlowHasCell(x + dx, z + dz);
            const uint32_t neighbor = outside ? 0 : volcanicFlowCell(x + dx, z + dz);
            double target = solid;
            if (!outside) {
                target = solidAltitude(groundAt(region, neighbor, sampleGround), volcanicDepositCell(deposits, neighbor));
                if (externalGround) target += externalGround(neighbor);
                if (const auto other = old.find(neighbor); other != old.end())
                    target += volcanicHydraulicDepth(kind, other->second.volumeM3);
            }
            const double drop = surface - target;
            const double slope = drop / std::sqrt(distance * distance + drop * drop);
            // Kelfoun (2011): basal resistance and terrain head control dense current runout.
            // A finite collapse head can drive material over a rim; drag drains this head every step.
            const double friction = (wet ? 0.25 : 0.048) + 0.052 / std::max(0.55, thickness);
            const double head = std::max(0.0, load.headM + drop - friction * distance);
            const double speed = lava ? lavaSpeed(slope, thickness, load.kelvin, load.silicaMassFraction)
                                      : std::min(43.0, std::sqrt(2.0 * Gravity * head));
            if (speed <= 0.0) continue;
            const double projected = oldSpeed > 1.0 ? (load.velocityX * dx + load.velocityZ * dz) / (oldSpeed * reach) : 0.0;
            const double heading = lava ? 1.0 : 0.36 + 0.64 * std::max(0.0, projected);
            const double rate = speed / distance;
            const double weight = rate * heading;
            out[i] = {neighbor, weight, head, speed * dx / reach, speed * dz / reach, outside};
            sum += weight;
            greatest = std::max(greatest, rate);
        }
        // Each donor sends at most one Courant-limited share. All fluxes use the old mobile layer.
        const double moving = std::min(0.85, greatest * dt);
        const double availableSpeed = greatest * VolcanicFlowCellM;
        const double lodging = lava ? 0.0 : 1.0 - core::exact::exp(-dt / (wet ? 4.0 : 7.0 + 6.0 * availableSpeed));
        const double settled = load.volumeM3 * lodging;
        if (settled > 0.0) resting.push_back({cell, load, settled, wet});
        balance.settledM3 += settled;
        const double mobile = load.volumeM3 - settled;
        auto retained = load;
        // Timestep-invariant momentum retention (zeroed on motionless stalls, smooth drag otherwise).
        const double retainDrag = greatest > 0.0 ? core::exact::exp(-0.25 * dt) : 0.0;
        retained.velocityX *= retainDrag;
        retained.velocityZ *= retainDrag;
        mixVolcanicMobile(next[cell], retained, mobile * (1.0 - moving));
        if (sum <= 0.0) continue;
        for (const auto& flux : out) {
            if (flux.weight <= 0.0) continue;
            const double moved = mobile * moving * flux.weight / sum;
            if (flux.outside) {
                balance.boundaryM3 += moved;
                continue;
            }
            auto carried = load;
            carried.headM = flux.headM;
            carried.velocityX = flux.velocityX;
            carried.velocityZ = flux.velocityZ;
            mixVolcanicMobile(next[flux.cell], carried, moved);
        }
    }
    old.swap(next);
    for (const auto& body : resting) settle(region, deposits, kind, body.cell, body.load, body.volume, body.wet, edits);
    return balance;
}

void VolcanicFlowEdits::touch(uint32_t cell) {
    const auto [x, z] = volcanicFlowCoordinates(cell);
    minX = std::min(minX, x); minZ = std::min(minZ, z);
    maxX = std::max(maxX, x); maxZ = std::max(maxZ, z);
}

VolcanicFlowPatch VolcanicFlowEdits::patch(const geometry::TangentAnchor& anchor) const {
    const double x = 0.5 * (minX + maxX) * VolcanicFlowCellM;
    const double z = 0.5 * (minZ + maxZ) * VolcanicFlowCellM;
    const double radius = 0.5 * VolcanicFlowCellM * core::exact::hypot(double(maxX - minX + 1), double(maxZ - minZ + 1));
    return {normalized(anchor.up * anchor.radius + anchor.east * x + anchor.south * z), radius};
}

} // namespace derivean::volcanism
