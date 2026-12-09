#pragma once

#include "runner/type/GpuContractContext.hpp"
#include "runner/type/GpuContractResults.hpp"

namespace derivean::application::test {

bool runSelectedGpuContract(const char* selector, const GpuContractContext& context);
GpuContractResults runFullGpuContracts(const GpuContractContext& context);
void printGpuContractSummary(const GpuContractResults& results);

} // namespace derivean::application::test
