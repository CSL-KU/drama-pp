#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <cstdint>
#include <cstring>
#include <dirent.h>
#include <sched.h>
#include <unistd.h>
#include "bank_mapping.h"

// Append L1D/L2/L3 indices using the current CPU's cache geometry.
// Assumes contiguous physical-address set bits; hashing/slices are not modeled.
void print_cache_set_indices(uint64_t address) {
    int cpu = sched_getcpu();
    if (cpu < 0) cpu = 0;
    const std::string cache_path = "/sys/devices/system/cpu/cpu" +
                                   std::to_string(cpu) + "/cache";
    uint64_t line_sizes[4] = {};
    uint64_t set_counts[4] = {};
    DIR* cache_dir = opendir(cache_path.c_str());
    if (cache_dir) {
        struct dirent* entry;
        while ((entry = readdir(cache_dir)) != nullptr) {
            if (strncmp(entry->d_name, "index", 5) != 0) continue;
            const std::string path = cache_path + "/" + entry->d_name + "/";
            unsigned int level;
            std::string type;
            uint64_t line_size, num_sets;
            if (!(std::ifstream(path + "level") >> level) || level < 1 || level > 3 ||
                !(std::ifstream(path + "type") >> type) ||
                (type != "Data" && type != "Unified")) continue;
            if (!(std::ifstream(path + "coherency_line_size") >> line_size) ||
                !(std::ifstream(path + "number_of_sets") >> num_sets)) continue;
            // Contiguous set bits require power-of-two geometry.
            if (line_size == 0 || (line_size & (line_size - 1)) != 0 ||
                num_sets == 0 || (num_sets & (num_sets - 1)) != 0) continue;
            line_sizes[level] = line_size;
            set_counts[level] = num_sets;
        }
        closedir(cache_dir);
    }

    for (int level = 1; level <= 3; ++level) {
        std::cout << ' ';
        if (set_counts[level] != 0) {
            std::cout << (address / line_sizes[level]) % set_counts[level];
        } else {
            std::cout << "N/A";
        }
    }
}

int main(int argc, char *argv[]) {
    bool print_cache = false;
    bool print_bg = false;
    bool print_rank = false;
    bool print_hierarchy = false;
    int option;
    while ((option = getopt(argc, argv, "cgrH")) != -1) {
        if (option == 'c') {
            print_cache = true;
        } else if (option == 'g') {
            print_bg = true;
        } else if (option == 'r') {
            print_rank = true;
        } else if (option == 'H') {
            print_hierarchy = true;
        } else {
            std::cerr << "Usage: " << argv[0]
                      << " [-c] [-g] [-r] [-H] <map file> <physical_address>\n"
                      << "  -c  Include L1D, L2, and L3 set indices\n"
                      << "  -g  Include bank-group ID (or N/A if absent in map)\n"
                      << "  -r  Include rank ID (or N/A if absent in map)\n"
                      << "  -H  Include full DRAM hierarchy IDs: bank_group subchannel channel\n";
            return 1;
        }
    }
    if (argc - optind != 2) {
        std::cerr << "Usage: " << argv[0]
                  << " [-c] [-g] [-r] [-H] <map file> <physical_address>\n"
                  << "  -c  Include L1D, L2, and L3 set indices\n"
                  << "  -g  Include bank-group ID (or N/A if absent in map)\n"
                  << "  -r  Include rank ID (or N/A if absent in map)\n"
                  << "  -H  Include full DRAM hierarchy IDs: bank_group subchannel channel\n";
        return 1;
    }
    try {
        const uint64_t address = drama::number(argv[optind + 1]);
        std::ifstream input(argv[optind]);
        if (!input) throw std::runtime_error(std::string("cannot open map file: ") + argv[optind]);
        const auto regions = drama::read_map(input);
        const uint64_t bank_num = drama::bank_id(regions, address);
        std::cout << "0x" << std::hex << address << ' ' << std::dec << bank_num;
        if (print_hierarchy) {
            uint64_t id = 0;
            if (drama::try_bank_group_id(regions, address, id)) std::cout << ' ' << id;
            else std::cout << " N/A";
            if (drama::try_subchannel_id(regions, address, id)) std::cout << ' ' << id;
            else std::cout << " N/A";
            if (drama::try_channel_id(regions, address, id)) std::cout << ' ' << id;
            else std::cout << " N/A";
        } else if (print_bg) {
            uint64_t bg_num = 0;
            if (drama::try_bank_group_id(regions, address, bg_num)) {
                std::cout << ' ' << bg_num;
            } else {
                std::cout << " N/A";
            }
        }
        if (print_rank) {
            uint64_t rk_num = 0;
            if (drama::try_rank_id(regions, address, rk_num)) {
                std::cout << ' ' << rk_num;
            } else {
                std::cout << " N/A";
            }
        }
        if (print_cache) print_cache_set_indices(address);
        std::cout << std::endl;
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    
    return 0;
}
