#include "MovingSurfaceChecks.hpp"
#include "SeparatedTransportChecks.hpp"
#include "SimulationTestSupport.hpp"
#include "ThroughFlowChecks.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "silicate-motion/fn/Acoustics.hpp"
#include "silicate-motion/fn/ApplyTransport.hpp"
#include "silicate-motion/fn/ConservativeFlux.hpp"
#include "silicate-stock/fn/LocalState.hpp"

namespace derivean::simulation::test {
namespace {

void checkAcoustics(int& failures) {
    const auto contact = motion::acousticContact(9., 0., 1., 1., 0., 3.);
    requireSimulationNear(failures, "Velocity continuity", contact.normalVelocity, 2., 1.e-14, "m/s");
    requireSimulationNear(failures, "Pressure continuity", contact.pressureDeviation, 7., 1.e-14, "Pa");
    const auto reverse = motion::acousticContact(1., 0., 3., 9., 0., 1.);
    requireSimulationCondition(failures,
                               contact.normalVelocity == -reverse.normalVelocity &&
                                   contact.pressureDeviation == reverse.pressureDeviation,
                               "No orientation bias at a panel edge");
    const auto packet = motion::fluxPacket(1., std::ldexp(.5, -world::internalEnergyFractionBits), {1.e-24, 0., 1.});
    requireSimulationCondition(failures,
                               packet && packet->mass > 0 && packet->internalEnergy == 0 && !packet->momentum[0] &&
                                   packet->momentum[2] > 0,
                               "Subquantum face components round independently");
}

void checkTransport(int& failures) {
    world::MaterialInventory inventory;
    chemistry::ElementMasses first{}, second{};
    first[chemistry::oxygen] = 1.;
    second[chemistry::silicon] = 1.;
    inventory.compositions = {magma::silicateRecipe(first), magma::silicateRecipe(second)};
    world::MaterialBlock block;
    block.portions.resize(2);
    block.ranges.resize(2);
    block.palette.push_back(0);
    inventory.nextIdentifier = 3;
    motion::Transport transport;
    transport.cells.resize(2);
    auto& left = transport.cells.front();
    auto& right = transport.cells.back();
    for (std::size_t index = 0; index < 2; ++index) {
        auto& cell = transport.cells[index];
        cell.plane = &block;
        auto& owner = block.portions[index];
        cell.stock = {&owner, 1};
        owner.composition = index;
        owner.identifier = index + 1;
        cell.initial = owner.balance = *world::makeBalance(8., 800.);
        cell.mass = 8.;
        cell.density = 1.;
        cell.impedance = 2.;
        cell.viscosity = 1.;
    }
    const world::Vector3Double normal{1., 0., 0.};
    requireSimulationCondition(failures,
                               motion::transportAcross(transport, left, right, normal, 1., 1., 500., 0.) &&
                                   left.change == world::MaterialBalance{} && right.change == world::MaterialBalance{},
                               "A hydrostatic column has no acoustic or diffusive drift");
    left.pressureDeviation = 4.;
    const auto sent = motion::transportAcross(transport, left, right, normal, 1., 1., 8., 3.);
    requireSimulationCondition(failures,
                               sent && left.change.mass == -right.change.mass &&
                                   left.change.internalEnergy == -right.change.internalEnergy &&
                                   left.change.momentum[0] == -right.change.momentum[0],
                               "Shared face posts the same integers to both owners");
    requireSimulationNear(failures, "Advected total plus absolute pressure work",
                          world::internalEnergyJoules(right.change), 110., 1.e-12, "J");
    double mechanicalChange = 0.;
    const auto applied = motion::applyTransport(transport, inventory, mechanicalChange);
    const auto& owners = block.portions;
    requireSimulationCondition(failures, applied && owners.size() == 3, "The incoming owner survives");
    if (!applied || owners.size() != 3) {
        return;
    }
    requireSimulationCondition(failures,
                               world::massKilograms(owners[0].balance) == 7. &&
                                   world::massKilograms(owners[1].balance) == 8. &&
                                   world::massKilograms(owners[2].balance) == 1.,
                               "One kilogram moved down the pressure gradient");
    const auto fractions = magma::silicateFractions(inventory.compositions.at(owners[2].composition)).value();
    requireSimulationNear(failures, "Oxygen follows the packet", fractions[chemistry::oxygen], 1., 1.e-12, "kg");
    const double kinetic = 2. / 7. + 2. / 9.;
    requireSimulationNear(failures, "Potential drop pays for internal and kinetic changes",
                          world::internalEnergyJoules(owners[0].balance) +
                              world::internalEnergyJoules(owners[1].balance) +
                              world::internalEnergyJoules(owners[2].balance) + kinetic,
                          1603., 3.e-10, "J");
    requireSimulationNear(failures, "Work counter", mechanicalChange, 3. - kinetic, 1.e-12, "J");
}

void checkReference(int& failures) {
    const auto state = magma::silicateAtPressure(1.e9, 3500.).value();
    interior::MantleShell shell{};
    shell.temperatureResponseToPotentialTemperature = 1.;
    shell.samplePressurePascals = 1.e9;
    shell.referenceTemperatureKelvin = 3500.;
    for (double offset : {0., -1.e6}) {
        const auto balance = world::makeBalance(2., 2. * (state.internalEnergyJoulesPerKilogram + offset));
        const auto reading = magma::localState(*balance, 2. / state.densityKilogramsPerCubicMeter, offset, shell);
        requireSimulationCondition(failures,
                                   reading && std::abs(reading->temperatureKelvin - 3500.) < 1.e-8 &&
                                       std::abs(reading->pressurePascals - 1.e9) < 1.e-3,
                                   "A change of chemical datum leaves the same local state");
    }
}
} // namespace

int runSilicateMotionTests() {
    int failures = 0;
    checkAcoustics(failures);
    checkTransport(failures);
    checkSweptVolume(failures);
    checkLayerCrossings(failures, 2);
    checkLayerCrossings(failures, 5);
    checkReference(failures);
    separated::checkThroughFlow(failures);
    separated::checkRemainders(failures);
    separated::checkRoundTrip(failures, 2);
    separated::checkRoundTrip(failures, 5);
    separated::checkDiffusion(failures);
    return failures;
}
} // namespace derivean::simulation::test
