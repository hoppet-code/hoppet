// Lock used by warnings_and_errors.f90 to serialise the output of warnings
// issued from different threads.
#include <mutex>

namespace {
  std::mutex warnings_mutex;
}

extern "C" void hoppet_warnings_lock()   {warnings_mutex.lock();}
extern "C" void hoppet_warnings_unlock() {warnings_mutex.unlock();}
