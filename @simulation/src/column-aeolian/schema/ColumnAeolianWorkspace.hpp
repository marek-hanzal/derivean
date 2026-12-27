#pragma once

#include "column-aeolian/schema/EdgeAeolianTransfer.hpp"

#include <vector>

namespace derivean::simulation::columnAeolian {

// Reusable thread-local scratch workspace for conservative parallel aeolian topographic transport.
struct ColumnAeolianWorkspace {
    std::vector<double> cellErodibilityFactor;
    std::vector<double> cellSolidCompetence;
    std::vector<double> cellSubaerialExposure;
    std::vector<double> cellDonorLimiter;
    std::vector<double> cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram;
    std::vector<double> cellDonorSoilStripRatio;
    std::vector<double> cellDonorCoverStripRatio;
    std::vector<double> cellDonorFelsicFraction;
    std::vector<double> edgeRawSignedMassKilograms;
    std::vector<EdgeAeolianTransfer> edgeTransfers;
    std::vector<double> chunkMaximumFluxRatePerSecond;
    std::vector<double> chunkSubaerialSolidAngleSteradians;
    std::vector<double> chunkTotalSolidAngleSteradians;
    std::vector<double> chunkTransportedMassKilograms;
};

} // namespace derivean::simulation::columnAeolian
