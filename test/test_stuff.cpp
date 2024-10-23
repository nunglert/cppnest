#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include "NestedSampling.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include <functional>
#include <dlfcn.h>
// #include <extxyz.h>

// Include the C library using extern "C"
// extern "C" {
//     #include "extxyz.h"
// }
// #include <cleri/cleri.h>

// Function pointer types for libextxyz functions
typedef int (*extxyz_write_ll_t)(FILE*, int, DictEntry*, DictEntry*, const char*);

// Helper function to dynamically load the library
void* load_library(const char* library_name) {
    void* handle = dlopen(library_name, RTLD_LAZY);
    if (!handle) {
        std::cerr << "Error loading library: " << dlerror() << std::endl;
        exit(EXIT_FAILURE);
    }
    return handle;
}

// Helper function to get function pointers from the loaded library
template <typename T>
T load_function(void* handle, const char* function_name) {
    dlerror();  // Clear any existing error
    T func_ptr = reinterpret_cast<T>(dlsym(handle, function_name));
    const char* error = dlerror();
    if (error) {
        std::cerr << "Error loading function " << function_name << ": " << error << std::endl;
        dlclose(handle);
        exit(EXIT_FAILURE);
    }
    return func_ptr;
}

class MyClass {
public:
    // Constructor accepting std::function
    MyClass(std::function<double()> func) : func(func) {}

    void callFunction() {
        auto res = func();
        std::cout << res << std::endl;
    }

private:
    std::function<double()> func;
};

int main() {

    // check if cmake DEBUG... 
    assert(false);
    

    // Load the library
    void* handle = dlopen("/home/nico/code/toy_ns/include/extxyz/libextxyz/libextxyz.so", RTLD_LAZY);
    if (!handle) {
        std::cerr << "Cannot open library: " << dlerror() << '\n';
        return 1;
    }

    // Load the desired function from the library
    typedef int (*extxyz_func)(...);  // Replace with actual function signature
    extxyz_func my_func = (extxyz_func)dlsym(handle, "function_name_in_lib");

    if (!my_func) {
        std::cerr << "Cannot load symbol: " << dlerror() << '\n';
        dlclose(handle);
        return 1;
    }

    // Use the function
    // my_func(...);  // Provide proper arguments

    // Close the library
    dlclose(handle);

    return 0;
}