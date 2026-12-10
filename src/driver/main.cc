#include "Driver.h"
int main(int argc, char** argv) {
    return artbl::cli::driverMain(artbl::cli::Words(argv + 1, argv + argc));
}
