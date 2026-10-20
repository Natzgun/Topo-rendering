#include "topology/app/Application.hpp"
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) {
    try {
        topology::RunOptions options;
        for (int i = 1; i < argc; ++i) {
            const std::string argument = argv[i];
            const auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + argument);
                return argv[++i];
            };
            if (argument == "--smoke-test") options.smokeTest = true;
            else if (argument == "--frames") {
                options.frames = std::stoi(value());
                if (options.frames < 1) throw std::invalid_argument("--frames must be positive");
            } else if (argument == "--screenshot") options.screenshot = value();
            else if (argument == "--shape") {
                const auto shape = value();
                if (shape == "torus") options.shape = topology::Shape::VerticalTorus;
                else if (shape == "sphere") options.shape = topology::Shape::Sphere;
                else if (shape == "horizontal") options.shape = topology::Shape::HorizontalTorus;
                else if (shape == "branched") options.shape = topology::Shape::BranchedTorus;
                else throw std::invalid_argument("Expected --shape torus|sphere|horizontal|branched");
            } else if (argument == "--mode") {
                const auto mode = value();
                if (mode != "reeb" && mode != "mapper") throw std::invalid_argument("Expected --mode reeb|mapper");
                options.mapper = mode == "mapper";
            } else if (argument == "--help") {
                std::cout << "Topology Lab\n  --shape torus|sphere|horizontal|branched\n  --mode reeb|mapper\n"
                    "  --frames N                 Render N frames in a hidden window\n"
                    "  --screenshot output.ppm    Save the last frame (first if interactive)\n"
                    "  --smoke-test               Exercise all surfaces and both graph modes\n";
                return 0;
            } else throw std::invalid_argument("Unknown option: " + argument);
        }
        return topology::Application(options).run();
    } catch (const std::exception& error) {
        std::cerr << "Topology Lab: " << error.what() << '\n';
        return 1;
    }
}
