#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include "NestedSampling.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include <functional>
#include <dlfcn.h>
#include <iostream>
#define PCRE2_CODE_UNIT_WIDTH 8

#include <pcre2.h>
#include <cleri/cleri.h>
#include <cleri/olist.h>
#include <extxyz.h>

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
    

    // // Load the library
    // void* handle = dlopen("/home/nico/code/toy_ns/include/extxyz/libextxyz/libextxyz.so", RTLD_LAZY);
    // if (!handle) {
    //     std::cerr << "Cannot open library: " << dlerror() << '\n';
    //     return 1;
    // }

    // // Load the desired function from the library
    // typedef int (*extxyz_func)(...);  // Replace with actual function signature
    // extxyz_func extxyz_write_ll  = (extxyz_func)dlsym(handle, "extxyz_write_ll");

    // if (!extxyz_write_ll ) {
    //     std::cerr << "Cannot load symbol: " << dlerror() << '\n';
    //     dlclose(handle);
    //     return 1;
    // }

    void* handle = load_library("/home/nico/code/toy_ns/include/extxyz/libextxyz/libextxyz.so");


    // Use the function
    // my_func(...);  // Provide proper arguments

    // Close the library
    dlclose(handle);

    return 0;
}