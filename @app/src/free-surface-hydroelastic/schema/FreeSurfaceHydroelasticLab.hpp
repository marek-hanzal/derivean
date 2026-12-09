#pragma once

#include "hydroelastic-channel/schema/HydroelasticChannelModel.hpp"
#include "hydroelastic-channel/schema/HydroelasticChannelStep.hpp"
#include "hydroelastic-channel/schema/HydroelasticChannelWorkspace.hpp"

namespace derivean::application::freeSurfaceLab {

struct FreeSurfaceHydroelasticLab {
    simulation::hydroelasticChannel::HydroelasticChannelModel model;
    simulation::hydroelasticChannel::HydroelasticChannelStep current;
    simulation::hydroelasticChannel::HydroelasticChannelStep trial;
    simulation::hydroelasticChannel::HydroelasticChannelWorkspace workspace;
    double initialMechanicalEnergyJoules;
};

} // namespace derivean::application::freeSurfaceLab
