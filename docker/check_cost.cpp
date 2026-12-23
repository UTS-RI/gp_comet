// Value and gradient of the SE(2) cost and of both homography residuals at pseudo-random states (compare the outputs
// of the original code and of docker/speedup.patch).
#include <cstdio>
#include <random>

#include "event_gp/cost_function.h"
#include "event_gp/se2_frontend.h"

int main()
{
    std::mt19937 gen(1);
    std::uniform_real_distribution<double> uni(-15.0, 15.0);
    std::normal_distribution<double> nor(0.0, 1.0);
    std::vector<celib::EventPtr> events;
    std::vector<int> ids;
    for(int i = 0; i < 1250; ++i)
    {
        // points along a few lines, as image edges give
        const double a = uni(gen);
        const int line = i % 5;
        events.emplace_back(new celib::Event(celib::Vec2(line < 3 ? a : 6.0*(line - 3) - 3.0, line < 3 ? 5.0*line - 5.0 + 0.3*a : a), i*1e-5));
        ids.push_back(i);
    }
    celib::HyperParam hyper;
    hyper.l2 = 0.25;
    hyper.sf2 = 1;
    hyper.sz2 = 0.001;
    celib::GpStateManager manager(celib::GpStateType::kSe2, 1.0/250);
    manager.setStartingTime(0);
    std::vector<double*> state;
    celib::CostFunctionSe2FrontEnd cost(events, ids, {}, manager, hyper, state, false, 0);
    const std::vector<int> sizes = cost.parameter_block_sizes();
    for(int trial = 0; trial < 5; ++trial)
    {
        std::vector<std::vector<double> > x, g;
        std::vector<double*> xp, gp;
        for(int s: sizes)
        {
            x.emplace_back(s);
            for(double& v: x.back()) v = trial*0.3*nor(gen);
            g.emplace_back(s);
        }
        for(auto& v: x) xp.push_back(v.data());
        for(auto& v: g) gp.push_back(v.data());
        double r = 0;
        cost.Evaluate(xp.data(), &r, gp.data());
        std::printf("se2 %.15e\n", r);
        for(auto& v: g) for(double d: v) std::printf("se2_grad %.15e\n", d);
    }
    std::vector<celib::EventPtr> part(events.begin(), events.begin() + 400);
    auto gp_pair = celib::fromEventsToGP(part, hyper);
    for(int i = 400; i < 440; ++i)
    {
        double h[8] = {1.01, 0.01, 0.4, -0.02, 0.99, -0.3, 1e-4, -1e-4}, d[8], r;
        double* hp[1] = {h};
        double* dp[1] = {d};
        celib::CostFunctionDiscreteHomographyFrontEnd f(events[i], std::get<1>(gp_pair), std::get<0>(gp_pair), hyper);
        celib::CostFunctionDiscreteInvHomographyFrontEnd b(events[i], std::get<1>(gp_pair), std::get<0>(gp_pair), hyper);
        f.Evaluate(hp, &r, dp);
        std::printf("homography %.15e %.15e %.15e\n", r, d[0], d[7]);
        b.Evaluate(hp, &r, dp);
        std::printf("inv_homography %.15e %.15e %.15e\n", r, d[0], d[7]);
    }
    return 0;
}
