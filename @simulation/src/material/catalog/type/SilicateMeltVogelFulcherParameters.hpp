#pragma once

namespace derivean::simulation::material {

struct SilicateMeltVogelFulcherParameters {
    double constantA; // log10(Pa*s)
    double constantB; // K
    double constantC; // K
};

} // namespace derivean::simulation::material
