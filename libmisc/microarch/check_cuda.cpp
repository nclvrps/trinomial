#include <cstdio>
#include <dlfcn.h>

typedef int (*cuDriverGetVersion_t)(int*);

int main() {
    // Load the NVIDIA driver library present on any machine with a GPU driver
    void* handle = dlopen("libcuda.so.1", RTLD_LAZY);
    if (!handle) {
        printf("Unknown (NVIDIA driver not found)\n");
        return 1;
    }

    auto cuDriverGetVersion = (cuDriverGetVersion_t)dlsym(handle, "cuDriverGetVersion");
    int driverVer = 0;

    if (cuDriverGetVersion && cuDriverGetVersion(&driverVer) == 0) {
        printf("%d.%d\n", driverVer / 1000, (driverVer % 1000) / 10);
    } else {
        printf("Unknown\n");
    }

    dlclose(handle);
    return 0;
}
