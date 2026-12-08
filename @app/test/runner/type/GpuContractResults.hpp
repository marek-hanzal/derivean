#pragma once

#include <utility>
#include <vector>

namespace derivean::application::test {

struct GpuContractResults {
    bool passed = true;
    std::vector<std::pair<const char*, bool>> summaryResults;
};

} // namespace derivean::application::test
