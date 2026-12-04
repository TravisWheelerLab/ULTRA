//
//  UltraError.hpp
//  ultraP
//
//  An error that ends an analysis: settings that cannot be used, a file
//  that cannot be opened or written, or a matrix too large for memory. The
//  library throws it rather than ending the process, so that a program using
//  the library can handle it; the ultra program prints what() and exits with
//  status 1. (Internal checks that only a bug could fail still abort.)
//

#ifndef UltraError_hpp
#define UltraError_hpp

#include <cstdarg>
#include <cstdio>
#include <stdexcept>
#include <string>

class UltraError : public std::runtime_error {
public:
  explicit UltraError(const std::string &what) : std::runtime_error(what) {}
};

// Throws an UltraError whose message is formatted as by printf.
#if defined(__GNUC__)
__attribute__((format(printf, 1, 2)))
#endif
[[noreturn]] inline void ThrowError(const char *format, ...) {
  char message[2048];
  va_list args;
  va_start(args, format);
  vsnprintf(message, sizeof(message), format, args);
  va_end(args);
  throw UltraError(message);
}

#endif /* UltraError_hpp */
