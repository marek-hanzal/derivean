#pragma once

namespace derivean::simulation::crackNeighborOpening {

enum class CrackNeighborOutcome { Held, AlreadyCritical, OpenedAtBridgeRupture };

struct CrackNeighborOpening {
    CrackNeighborOutcome outcome;
    double availableBeforeJoules;
    double availableAfterJoules;
    double separationCostJoules;
    double maximumLigamentAreaSquareMeters;
    double separationWorkJoules;
    double excessReleaseJoules;
};

} // namespace derivean::simulation::crackNeighborOpening
