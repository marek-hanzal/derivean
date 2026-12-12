#pragma once
#include "planet/schema/TransferSite.hpp"

namespace derivean::simulation::planet {
struct MaterialTransfer {
    TransferSite first;
    TransferSite second;
};
} // namespace derivean::simulation::planet
