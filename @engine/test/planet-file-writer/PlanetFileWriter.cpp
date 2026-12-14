#include "planet-file/fn/PlanetFile.hpp"

#include <csignal>
#include <exception>
#include <sys/resource.h>
#include <unistd.h>

namespace {
void stopOnFileSizeLimit(int) {
    ::kill(::getpid(), SIGSTOP);
}
} // namespace

int main(int argumentCount, char* arguments[]) try {
    if (argumentCount != 2) {
        return 2;
    }
    struct sigaction action{};
    action.sa_handler = stopOnFileSizeLimit;
    static_cast<void>(sigemptyset(&action.sa_mask));
    sigset_t signals;
    static_cast<void>(sigemptyset(&signals));
    static_cast<void>(sigaddset(&signals, SIGXFSZ));
    constexpr struct rlimit limit{512, 512};
    if (::sigaction(SIGXFSZ, &action, nullptr) != 0 || ::sigprocmask(SIG_UNBLOCK, &signals, nullptr) != 0 ||
        ::setrlimit(RLIMIT_FSIZE, &limit) != 0) {
        return 2;
    }
    const std::vector<std::byte> replacement(8192, std::byte{0x56});
    return derivean::engine::planetFile::writePlanetFileAtomically(arguments[1], replacement) ? 1 : 0;
} catch (const std::exception&) {
    return 2;
}
