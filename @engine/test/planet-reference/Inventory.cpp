#include "Inventory.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <limits>
#include <print>

namespace derivean::engine::test::planetReference {
namespace {
using world::CompensatedSum;
constexpr double epsilon = std::numeric_limits<double>::epsilon();

struct VectorSum {
    std::array<CompensatedSum, 3> components{};
    CompensatedSum magnitudes{};

    void add(Vector3Double value) {
        accumulate(components[0], value.coordinateX);
        accumulate(components[1], value.coordinateY);
        accumulate(components[2], value.coordinateZ);
        accumulate(magnitudes, computeVectorLength(value));
    }

    double length() const {
        return world::computeVectorLength({combined(components[0]), combined(components[1]), combined(components[2])});
    }
};

std::size_t materialColumnBytes(std::span<const ThermodynamicState> material) {
    std::size_t bytes = material.size_bytes();
    for (const auto& state : material) {
        bytes += state.components.size() * sizeof(state.components.front());
    }
    return bytes;
}
} // namespace

Inventory measureInventory(const world::MatterView& matter, std::span<const ThermodynamicState> material,
                           const GravityMechanics& mechanics) {
    using namespace simulation::thermodynamics;
    const auto& fields = *matter->fields;
    const auto count = fields.extents.size();
    require(fields.revision == 1 && mechanics.field && mechanics.field->fields == matter->fields &&
                mechanics.volumes.size() == count && material.size() == count,
            "inventory must use the exact year-zero publication");
    require(!world::hasMaterialFieldGradients(fields), "uniform force and momentum accounting requires S05 homogeneous "
                                                       "volume inventories");
    CompensatedSum iron{}, silicate{}, volume{}, internal{}, kinetic{};
    VectorSum momentum, angularMomentum, force, torque;
    for (std::size_t point = 0; point < count; ++point) {
        for (const auto& component : world::pointComponents(fields, point)) {
            require(component.component == ironComponent || component.component == forsteriteComponent,
                    "unexpected constituent in the initial inventory");
            accumulate(component.component == ironComponent ? iron : silicate, component.kilograms);
        }
        const auto& gravity = mechanics.volumes[point];
        const auto volumeMomentum = fields.momentumKilogramMetersPerSecond[point];
        require(volumeMomentum == Vector3Double{}, "initialization changed a local momentum from rest");
        momentum.add(volumeMomentum);
        angularMomentum.add(computeCrossProduct(gravity.centroidMeters, volumeMomentum));
        force.add(gravity.forceNewtons);
        torque.add(addVectors(computeCrossProduct(gravity.centroidMeters, gravity.forceNewtons),
                              gravity.torqueAboutCentroidNewtonMeters));
        accumulate(kinetic, computeVectorLengthSquared(volumeMomentum) / (2 * mechanics.field->massesKilograms[point]));
        accumulate(volume, materialVolumeCubicMeters(fields.extents[point]));
        accumulate(internal, fields.internalEnergyJoules[point]);
    }
    const Inventory result{
        combined(iron),   combined(silicate), combined(volume), combined(internal), mechanics.potentialEnergyJoules,
        combined(kinetic)};
    const double forceBudget = 64 * epsilon * combined(force.magnitudes);
    const double torqueBudget = 64 * epsilon * combined(torque.magnitudes);
    compare(force.length(), 0, "isolated S05 force sum N", forceBudget);
    compare(torque.length(), 0, "isolated S05 torque sum N m", torqueBudget);
    compare(result.ironKilograms, parameters.ironMassFraction * parameters.massKilograms, "inventory Fe kg",
            64 * epsilon * result.ironKilograms);
    compare(result.silicateKilograms, parameters.silicateMassFraction * parameters.massKilograms,
            "inventory Mg2SiO4 kg", 64 * epsilon * result.silicateKilograms);
    std::println("inventory revision={} volumes={} fields-B={} index-B={} thermal-payload-B={} gravity-payload-B={} "
                 "Fe-kg={:.17g} Mg2SiO4-kg={:.17g} V-m^3={:.17g} U-J={:.17g} Omega-J={:.17g} K-J={:.17g} "
                 "momentum-kg*m/s={:.12g} angular-kg*m^2/s={:.12g} force-N={:.12g}/{:.12g} torque-N*m={:.12g}/{:.12g}",
                 fields.revision, count, world::materialStorageBytes(fields), world::indexStorageBytes(*matter),
                 materialColumnBytes(material), count * (sizeof(mechanics.volumes.front()) + sizeof(double)),
                 result.ironKilograms, result.silicateKilograms, result.volumeCubicMeters, result.internalJoules,
                 result.potentialJoules, result.kineticJoules, momentum.length(), angularMomentum.length(),
                 force.length(), forceBudget, torque.length(), torqueBudget);
    return result;
}

void compareInventory(const Inventory& current, const Inventory& control) {
    // At initialization S08 only exchanges conserved inventory. The same domain and no mechanical inputs remain.
    compare(current.ironKilograms, control.ironKilograms, "Fe change kg", 64 * epsilon * control.ironKilograms);
    compare(current.silicateKilograms, control.silicateKilograms, "Mg2SiO4 change kg",
            64 * epsilon * control.silicateKilograms);
    compare(current.volumeCubicMeters, control.volumeCubicMeters, "occupied volume change m³",
            64 * epsilon * control.volumeCubicMeters);
    compare(current.internalJoules, control.internalJoules, "internal energy change J",
            64 * epsilon * std::abs(control.internalJoules));
    compare(current.kineticJoules, control.kineticJoules, "kinetic energy change J");
    std::println("inventory-delta dU-J={:.12g} dOmega-J={:.12g} dEnergy-J={:.12g}",
                 current.internalJoules - control.internalJoules, current.potentialJoules - control.potentialJoules,
                 (current.internalJoules - control.internalJoules) +
                     (current.potentialJoules - control.potentialJoules));
}
} // namespace derivean::engine::test::planetReference
