#pragma once

#include "buoyancy-spectrum/schema/ShearWorkspace.hpp"
#include "counterflow-heat/schema/HeatAllowance.hpp"
#include "fault-history/schema/FaultWorkspace.hpp"
#include "mantle-flow/schema/MantleResponse.hpp"
#include "mantle-transport/schema/MantleDonor.hpp"
#include "plate-transport/schema/PlateWorkspace.hpp"
#include "relief-potential/schema/ReliefWorkspace.hpp"
#include "thrust-drive/schema/ThrustDrive.hpp"
#include "world-balance/schema/MaterialBalance.hpp"
#include "world-magma/schema/MagmaInventory.hpp"
#include "world-underthrust/schema/Underthrust.hpp"

#include <array>
#include <vector>

namespace derivean::simulation::planet {

// Reused only within a single private advance. Never part of a checkpoint.
struct MantleWorkspace {
    world::MagmaInventory magma{};
    std::vector<world::Underthrust> underthrusts;
    std::vector<ThrustDrive> thrustDrives;
    std::vector<std::size_t> thrustIndex;
    std::vector<MantleResponse> responses;
    std::vector<MantleResponse> forcing;
    std::vector<double> requiredJoulesPerKelvin;
    std::vector<double> conductances;
    std::vector<double> rates;
    std::vector<double> upperResistancePascalsPerVolumeRate;
    // Signed lateral requests over the interval. An empty basal span requests no adjustment.
    std::vector<double> basalKilograms;
    std::vector<double> surfaceKilograms;
    std::vector<double> sheetFractions;
    std::vector<MantleDonor> donors;
    std::vector<world::QuantityCount> faceMassCounts;
    std::vector<world::MaterialBalance> opening;
    std::vector<world::MaterialBalance> result;
    std::vector<world::MaterialBalance> privateTransfers;
    std::vector<HeatAllowance> heatAllowances;
    std::vector<double> counterflowJoules;
    ShearWorkspace shear;
    ReliefWorkspace relief;
    std::vector<std::array<double, 2>> reliefLoads;
    FaultWorkspace faults;
    PlateWorkspace plate;
};

} // namespace derivean::simulation::planet
