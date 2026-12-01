#include "feature_mesh.hpp"
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
void usage() {
    std::cerr << "Usage: mesh_simplify INPUT.obj OUTPUT.obj (--faces N | --ratio R) [options]\n"
        "  --ratio R           retained face fraction, 0 < R <= 1\n"
        "  --sharp-angle D     dihedral threshold in degrees (default 40)\n"
        "  --corner-angle D    chain turn lock threshold in degrees (default 35)\n"
        "  --feature-tol T     chain deviation / longest bbox side (default 0.001)\n"
        "  --normal-angle D    max per-step normal change, 0 < D <= 90 (default 65)\n"
        "Geometry-only triangle OBJ. Exit: 0 target met, 2 valid constrained result, 1 error.\n";
}
template<class T> T parse(std::string_view s) {
    T x{}; auto r=std::from_chars(s.data(),s.data()+s.size(),x);
    if (r.ec!=std::errc{} || r.ptr!=s.data()+s.size()) throw std::invalid_argument("bad number: "+std::string(s));
    return x;
}
}
int main(int argc,char** argv) {
    if (argc==2 && std::string_view(argv[1])=="--help") { usage(); return 0; }
    if (argc<5 || (argc-3)%2) { usage(); return 1; }
    try {
        fm::Options opt; bool has_target=false; std::size_t target=0; double ratio=0;
        for (int i=3; i<argc; i+=2) {
            std::string_view k=argv[i], v=argv[i+1];
            if (k=="--faces" || k=="--ratio") {
                if (has_target) throw std::invalid_argument("supply exactly one target");
                has_target=true;
                if (k=="--faces") target=parse<std::size_t>(v);
                else { ratio=parse<double>(v); if (!(ratio>0 && ratio<=1)) throw std::invalid_argument("ratio must be in (0,1]"); }
            } else if (k=="--sharp-angle") opt.sharp_angle_deg=parse<double>(v);
            else if (k=="--corner-angle") opt.corner_angle_deg=parse<double>(v);
            else if (k=="--feature-tol") opt.feature_tolerance=parse<double>(v);
            else if (k=="--normal-angle") opt.max_normal_change_deg=parse<double>(v);
            else throw std::invalid_argument("unknown option: "+std::string(k));
        }
        if (!has_target) throw std::invalid_argument("expected --faces or --ratio");
        if (std::filesystem::exists(argv[2]) && std::filesystem::equivalent(argv[1],argv[2]))
            throw std::invalid_argument("output must differ from input");
        auto mesh=fm::read_obj(argv[1]);
        if (ratio) target=static_cast<std::size_t>(std::ceil(ratio*mesh.faces.size()));
        auto t=std::chrono::steady_clock::now(); auto s=fm::simplify(mesh,target,opt);
        double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t).count();
        fm::write_obj(argv[2],mesh);
        std::cout << "faces="<<s.input_faces<<" -> "<<s.output_faces<<" target="<<target
                  <<" status="<<(s.target_reached?"target_met":"constraint_limited")
                  <<"\ninput_boundary_edges="<<s.boundary_edges<<" input_crease_edges="<<s.crease_edges
                  <<" locked_vertices="<<s.locked_vertices<<" max_chain_bound_rel="<<s.max_feature_bound
                  <<"\ncollapses="<<s.collapses<<" passes="<<s.passes<<" simplify_seconds="<<sec<<'\n';
        return s.target_reached ? 0 : 2;
    } catch (const std::exception& e) { std::cerr<<"mesh_simplify: "<<e.what()<<'\n'; return 1; }
}
