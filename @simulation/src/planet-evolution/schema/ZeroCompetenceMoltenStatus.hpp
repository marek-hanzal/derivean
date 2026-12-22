#pragma once

namespace derivean::simulation::planetEvolution {

// Global magma-ocean competence and hot silicate surface classification across all planetary columns.
struct ZeroCompetenceMoltenStatus {
    bool allZeroCompetence = false;
    bool allDeepMolten = false;
    bool anyHotSilicateSurface = false;
};

} // namespace derivean::simulation::planetEvolution
