#include "City.h"
#include <iostream>
#include <string>
int main(int argc, char **argv) {
    for (int i=1;i<argc;++i) {
        const std::string key(argv[i]);
        std::cout << key;
        for (int j=0;j<64;++j) std::cout << " " << CityHash64WithSeed(key.data(),key.size(),j)%128;
        std::cout << "\n";
    }
}
