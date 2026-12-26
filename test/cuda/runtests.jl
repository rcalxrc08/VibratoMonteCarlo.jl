# GPU tests, opt-in: they need an NVIDIA GPU and download the CUDA artifacts, so they are not part of runtests.jl. Run with
#     julia --project=test/cuda -e 'import Pkg; Pkg.instantiate(); include("test/cuda/runtests.jl")'
using CUDA, Test, VibratoMonteCarlo, FinancialMonteCarlo, FinancialFFT, FinancialToolbox, HyperDualNumbers, ForwardDiff
const VMC = VibratoMonteCarlo
CUDA.functional() || error("no functional CUDA device")
# Every GPU array is used whole: an indexing by scalars is a bug.
CUDA.allowscalar(false)

value_and_derivatives(x::Hyper) = [x.value, x.epsilon1, x.epsilon12]
parts(x) = x isa Hyper ? value_and_derivatives(x) : [x]
hyper_of(x) = hyper(x, 1.0, 1.0, 0.0)
rf = ZeroRate(0.02)
eu = EuropeanOption(1.0, 100.0)
bin = BinaryEuropeanOption(1.0, 100.0)
smile = FinancialMonteCarlo.EuropeanOptionSmile(1.0, [90.0, 100.0, 115.0], [true, false, true])
bs(S, σ = 0.2) = (BlackScholesProcess(σ), Underlying(S, 0.0))
kou(S) = (KouProcess(0.2, 5.0, 0.3, 30.0, 20.0), Underlying(S, 0.0))
merton(S) = (MertonProcess(0.2, 5.0, -0.05, 0.1), Underlying(S, 0.0))
var_gamma(S; κ = 0.2) = (VarianceGammaProcess(0.2, -0.15, κ), Underlying(S, 0.0))
nig(S) = (NormalInverseGaussianProcess(0.2, -0.1, 0.2), Underlying(S, 0.0))
heston(S) = (HestonProcess(0.2, 0.2, 0.0, 0.2, 0.2, 0.2), Underlying(S, 0.0))
gl = VibratoMonteCarloGaussLegendre()
lewis = LewisMethod(400.0, 200000)
gpu(method = FinancialMonteCarlo.StandardMC(); n = 100_000, steps = 10) = MonteCarloConfiguration(n, steps; sampling = method, mode = FinancialMonteCarlo.CudaMode())
cpu(method = FinancialMonteCarlo.StandardMC(); n = 100_000, steps = 10) = MonteCarloConfiguration(n, steps; sampling = method)

@testset "CUDA" begin
    # The matrix of paths × nodes on the device against the per path integration on the host: ≤ 3.9e-11 observed.
    @testset "inner integration, device against host" begin
        mu = hyper.(log(100.0) .+ 0.2 .* randn(2_000), 1.0, 1.0, 0.0)
        sigma = hyper(0.06, 0.0, 0.0, 0.0)
        for vb_mc in (gl, VibratoMonteCarloAnalytic(), VMC.VibratoMonteCarloGaussHermite(64)), opt in (eu, bin, smile)
            args = VMC.LRMInterfaceArguments(VMC.init_lrm_vec(vb_mc, cpu(), mu), opt)
            host = VMC.lrm_paths(mu, sigma, args, cpu(), vb_mc)
            host = host isa AbstractVector{<:AbstractVector} ? permutedims(reduce(hcat, host)) : host
            device = Array(VMC.lrm_paths(CuArray(mu), sigma, args, gpu(), vb_mc))
            @test all(all(isapprox.(getfield.(device, f), getfield.(host, f); atol = 1e-9)) for f in (:value, :epsilon1, :epsilon12))
        end
    end

    # VibratoMonteCarloStandard draws its inner samples with CURAND, so the host is no reference: a smile on the device
    # (its node terms once, #87) against its strikes priced one at a time on the same draws (seeded alike): equal with
    # StandardMC, 7e-12 on entries up to 2.5e3 with AntitheticMC (the pairs summed in another order).
    @testset "inner integration, Standard smile against its strikes" begin
        mu = CuArray(hyper.(log(100.0) .+ 0.2 .* randn(2_000), 1.0, 1.0, 0.0))
        sigma = hyper(0.06, 0.0, 0.0, 0.0)
        vb_mc = VibratoMonteCarloStandard(64)
        for sampling in (FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC())
            mc = gpu(sampling)
            draw(opt) = (FinancialMonteCarlo.set_seed!(mc); Array(VMC.lrm_paths(mu, sigma, VMC.LRMInterfaceArguments(VMC.init_lrm_vec(vb_mc, mc, mu), opt), mc, vb_mc)))
            whole = draw(smile)
            strikes = reduce(hcat, [draw(EuropeanOption(1.0, K, c)) for (K, c) in zip(smile.K, smile.isCall)])
            @test all(all(isapprox.(getfield.(whole, f), getfield.(strikes, f); atol = 1e-9)) for f in (:value, :epsilon1, :epsilon12))
        end
    end

    # The same CURAND draws as FinancialMonteCarlo's GPU Heston, which floors the variance at 0 instead of eps: 1.4e-8 observed.
    @testset "Heston paths" begin
        mc = gpu(; n = 4_000)
        FinancialMonteCarlo.set_seed!(mc)
        (V, X) = VMC.simulate_with_vol(heston(100.0)..., rf, mc, 1.0)
        FinancialMonteCarlo.set_seed!(mc)
        @test Array(X) ≈ Array(FinancialMonteCarlo.simulate(heston(100.0)..., rf, mc, 1.0)) rtol = 1e-6
        @test V isa CuArray
    end

    # Plain MC draws G_T on the device (FinancialMonteCarlo's Gamma and inverse Gaussian kernel), so only its law can be
    # compared with the host: the empirical distribution function at the deciles, within 4 standard errors.
    @testset "G_T drawn on the device" begin
        n = 200_000
        for (model, _) in (var_gamma(100.0), nig(100.0))
            law = FinancialMonteCarlo.compute_subordinator_law(model, model.κ, 1.0)
            (G_T, weight) = VMC.simulate_subordinator(model, gpu(; n = n), 1.0)
            @test G_T isa CuArray
            @test weight === true
            G = Array(G_T)
            for p = 0.1:0.1:0.9
                @test abs(count(<=(VMC.Distributions.quantile(law, p)), G) / n - p) < 4 * sqrt(p * (1 - p) / n)
            end
            # set_seed! makes the draws reproducible (the kernel is seeded from the host generator), a new seed changes them
            draw(mc) = (FinancialMonteCarlo.set_seed!(mc); Array(VMC.simulate_subordinator(model, mc, 1.0)[1]))
            @test draw(gpu(; n = n)) == draw(gpu(; n = n))
            @test draw(gpu(; n = n)) != draw(MonteCarloConfiguration(n, 10; mode = FinancialMonteCarlo.CudaMode(), seed = 7))
        end
        # the weight of κ and T on the device, against the host on the same G_T: ≤ 1e-15 observed
        model, _ = var_gamma(100.0; κ = hyper_of(0.2))
        (G_T, weight) = VMC.simulate_subordinator(model, gpu(; n = 10_000), hyper_of(1.0))
        @test weight isa CuArray
        host_weight = map(g -> VMC.v_mod(VMC.subordinator_log_density(model, g, hyper_of(1.0), model.κ)), Array(G_T))
        @test all(isapprox.(value_and_derivatives.(Array(weight)), value_and_derivatives.(host_weight); rtol = 1e-12))
    end

    # AntitheticMC draws the quantiles of G_T on the host and uploads them, so the device gives the host result: ≤ 1.5e-15
    # observed. The antithetic halves are ordered as FinancialMonteCarlo's path_sides. (FinancialMonteCarlo refuses SobolMC
    # in CudaMode.)
    @testset "antithetic G_T as the host" begin
        anti = FinancialMonteCarlo.AntitheticMC()
        cases = ((var_gamma(hyper_of(100.0)), eu), (var_gamma(100.0; κ = hyper_of(0.2)), eu), (nig(hyper_of(100.0)), bin))
        for (model, opt) in cases
            @test value_and_derivatives(pricer(model..., rf, VibratoSaltando(gpu(anti), gl), opt)) ≈ value_and_derivatives(pricer(model..., rf, VibratoSaltando(cpu(anti), gl), opt)) rtol = 1e-12
            @test value_and_derivatives(pricer(model..., rf, VMC.ConditionalSaltando(gpu(anti)), opt)) ≈ value_and_derivatives(pricer(model..., rf, VMC.ConditionalSaltando(cpu(anti)), opt)) rtol = 1e-12
        end
        for (model, _) in (var_gamma(100.0), nig(100.0))
            law = FinancialMonteCarlo.compute_subordinator_law(model, model.κ, 1.0)
            mc = gpu(anti; n = 10_000)
            G = Array(VMC.simulate_subordinator(model, mc, 1.0)[1])
            sides = FinancialMonteCarlo.path_sides(reshape(1:mc.Nsim, :, 1), mc)
            first_half, second_half = (vec(collect(side[1])) for side in sides)
            @test VMC.Distributions.cdf.(law, G[first_half]) .+ VMC.Distributions.cdf.(law, G[second_half]) ≈ ones(length(first_half)) rtol = 1e-8
        end
        device = pricer(nig(hyper_of(100.0))..., rf, VibratoSaltando(gpu(anti), gl), smile)
        host = pricer(nig(hyper_of(100.0))..., rf, VibratoSaltando(cpu(anti), gl), smile)
        @test reduce(vcat, value_and_derivatives.(device)) ≈ reduce(vcat, value_and_derivatives.(host)) rtol = 1e-12
        # a smile with its strikes on the device, in either mode: its options are built on the host
        cu_smile = FinancialMonteCarlo.EuropeanOptionSmile(1.0, CuArray([90.0, 100.0, 115.0]), CuArray([true, false, true]))
        @test reduce(vcat, value_and_derivatives.(pricer(nig(hyper_of(100.0))..., rf, VibratoSaltando(gpu(anti), gl), cu_smile))) ≈ reduce(vcat, value_and_derivatives.(device)) rtol = 1e-12
        @test reduce(vcat, value_and_derivatives.(pricer(nig(hyper_of(100.0))..., rf, VibratoSaltando(cpu(anti), gl), cu_smile))) ≈ reduce(vcat, value_and_derivatives.(host)) rtol = 1e-12
    end

    # The last jumps gathered on the device, against the old host algorithm on the same draws: the CURAND diffusion again,
    # taken to the host, the same JumpList of FinancialMonteCarlo (same host generator state), and path by path its jumps
    # in time order added to the row, the grid point before the step of the last jump plus the jumps of that step.
    @testset "last jumps on the device" begin
        for (model, und) in (kou(hyper_of(100.0)), merton(hyper_of(100.0))), sampling in (FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC())
            mc = gpu(sampling; n = 20_000)
            FinancialMonteCarlo.set_seed!(mc)
            (T_jumps, X_f) = VMC.simulate_log_with_jump_times(model, und, rf, mc, 1.0)
            @test T_jumps isa CuArray && X_f isa CuArray
            FinancialMonteCarlo.set_seed!(mc)
            drift = rf.r - VMC.drift_correction(model)
            X = FinancialMonteCarlo.get_matrix_type(mc, model, typeof(drift))
            FinancialMonteCarlo.simulate!(X, FinancialMonteCarlo.BrownianMotion(model.σ, drift), mc, 1.0)
            X = Array(X)
            jumps = FinancialMonteCarlo.JumpList{Float64}()
            FinancialMonteCarlo.add_jumps!(jumps, model, mc, 1.0)
            offsets, steps, sizes = FinancialMonteCarlo.jumps_by_path(jumps, mc.Nsim)
            T_ref = zeros(mc.Nsim)
            X_ref = zeros(mc.Nsim)
            for i = 1:mc.Nsim
                row = X[i, :]
                path_jumps = offsets[i]:(offsets[i+1]-1)
                last_idx = 0
                jumps_in_step = 0.0
                for k in path_jumps[sortperm(steps[path_jumps])]
                    row[steps[k]:end] .+= sizes[k]
                    jumps_in_step = steps[k] == last_idx ? jumps_in_step + sizes[k] : sizes[k]
                    last_idx = steps[k]
                    T_ref[i] = (last_idx - 2) / mc.Nstep
                    X_ref[i] = row[last_idx-1] + jumps_in_step
                end
            end
            @test count(>(0), T_ref) > mc.Nsim / 2
            @test Array(T_jumps) ≈ T_ref rtol = 1e-14
            @test all(all(isapprox.(value_and_derivatives(x), value_and_derivatives(log(und.S0) + y); rtol = 1e-12)) for (x, y) in zip(Array(X_f), X_ref))
        end
    end

    # CURAND paths, so only against the references. Worst relative errors over 6 GPU seeds with 100k paths (value, delta,
    # gamma): ≤ 1.2e-2, 5.3e-3, 1.0e-2 and 9.3e-2 for the gamma of the binary; the tolerances are about twice those.
    @testset "against references" begin
        anti = FinancialMonteCarlo.AntitheticMC()
        bs_ref = value_and_derivatives(blsprice(hyper_of(100.0), 100.0, 0.02, 1.0, 0.2, 0.0))
        tol = [2.5e-2, 1e-2, 2e-2]
        cases = ((pricer(bs(hyper_of(100.0))..., rf, Vibrato(gpu(), gl), eu), bs_ref, tol), (pricer(bs(hyper_of(100.0))..., rf, Vibrato(gpu(anti), gl), eu), bs_ref, tol), (pricer(bs(hyper_of(100.0))..., rf, Vibrato(gpu(anti), VibratoMonteCarloStandard(64)), eu), bs_ref, tol), (pricer(bs(hyper_of(100.0))..., rf, Vibrato(gpu(), gl), bin), value_and_derivatives(blsbin(hyper_of(100.0), 100.0, 0.02, 1.0, 0.2, 0.0)), [2.5e-2, 1e-2, 0.2]), (pricer(heston(hyper_of(100.0))..., rf, Vibrato(gpu(), gl), eu), value_and_derivatives(pricer(heston(hyper_of(100.0))..., rf, lewis, eu)), tol), (pricer(kou(hyper_of(100.0))..., rf, VibratoSaltando(gpu(), gl), eu), value_and_derivatives(pricer(kou(hyper_of(100.0))..., rf, lewis, eu)), tol), (pricer(kou(hyper_of(100.0))..., rf, VMC.ConditionalSaltando(gpu()), eu), value_and_derivatives(pricer(kou(hyper_of(100.0))..., rf, lewis, eu)), tol))
        for (res, ref, tol) in cases
            @test all(abs.(value_and_derivatives(res) .- ref) .< tol .* abs.(ref))
        end
        # G_T from the device sampler: worst relative errors over 6 seeds (value, delta, gamma) 1.2e-3, 1.7e-3, 1.5e-3.
        for model in (var_gamma(hyper_of(100.0)), nig(hyper_of(100.0))), method in (mc -> VibratoSaltando(mc, gl), VMC.ConditionalSaltando)
            ref = value_and_derivatives(pricer(model..., rf, lewis, eu))
            @test all(abs.(value_and_derivatives(pricer(model..., rf, method(gpu()), eu)) .- ref) .< [2.5e-3, 3.5e-3, 3e-3] .* abs.(ref))
        end
        smile_res = pricer(bs(hyper_of(100.0))..., rf, Vibrato(gpu(), gl), smile)
        smile_ref = blsprice.(hyper_of(100.0), [90.0, 100.0, 115.0], 0.02, 1.0, 0.2, 0.0, [true, false, true])
        @test all(abs(r.value - q.value) < 2.5e-2 * q.value for (r, q) in zip(smile_res, smile_ref))
    end

    # Nested ForwardDiff duals on the device, on the same CURAND draws as hyper duals.
    @testset "ForwardDiff Hessian" begin
        hess = ForwardDiff.hessian(x -> pricer(bs(x[1], x[2])..., rf, Vibrato(gpu(), gl), eu), [100.0, 0.2])
        @test hess[1, 1] ≈ pricer(bs(hyper_of(100.0))..., rf, Vibrato(gpu(), gl), eu).epsilon12 rtol = 1e-10
        @test hess[2, 2] ≈ pricer(bs(100.0, hyper_of(0.2))..., rf, Vibrato(gpu(), gl), eu).epsilon12 rtol = 1e-10
        @test hess[1, 2] ≈ pricer(bs(hyper(100.0, 1.0, 0.0, 0.0), hyper(0.2, 0.0, 1.0, 0.0))..., rf, Vibrato(gpu(), gl), eu).epsilon12 rtol = 1e-10
    end

    # The FFT density of the last step (Vibrato and PureLRM on non-Ito processes) is computed and evaluated on the device.
    @testset "FFT density on the device" begin
        an = VibratoMonteCarloAnalytic()
        for (model, und) in (kou(hyper_of(100.0)), nig(hyper_of(100.0)), var_gamma(hyper_of(100.0); κ = 0.1))
            # the FFTs of the device and of the host: values within 2.1e-15, the moments of the grid within 1e-14
            host_law = VMC.fft_step_law(model, und, rf, 0.25)
            device_law = VMC.fft_step_law(model, und, rf, 0.25, FinancialMonteCarlo.CudaMode())
            @test device_law.density.values isa CuArray
            @test maximum(abs.(Array(device_law.density.values) .- host_law.density.values)) < 1e-13
            @test device_law.mean ≈ host_law.mean atol = 1e-13
            @test device_law.std ≈ host_law.std rtol = 1e-12
            # the integration of the same paths with the same law (the device one, also taken to the host), device against
            # host: values ≤ 1.2e-13, gammas ≤ 1.1e-12 apart (absolute)
            same_law = VMC.FFTStepLaw(FinancialFFT.adapt(Array, device_law.density), device_law.mean, device_law.std)
            S = hyper.(100.0 .* exp.(0.2 .* randn(3_000)), 1.0, 1.0, 0.0)
            for opt in (eu, bin, smile)
                host = VMC.aug_paths(same_law, opt, an, S, cpu())
                host = host isa AbstractVector{<:AbstractVector} ? permutedims(reduce(hcat, host)) : host
                device = Array(VMC.aug_paths(device_law, opt, an, CuArray(S), gpu()))
                @test all(all(isapprox.(value_and_derivatives(x), value_and_derivatives(y); rtol = 1e-12, atol = 1e-11)) for (x, y) in zip(device, host))
            end
            # PureLRM has no paths: the device gives the host result up to the FFTs
            for opt in (eu, bin)
                @test value_and_derivatives(pricer(model, und, rf, PureLRM(gpu(), an), opt)) ≈ value_and_derivatives(pricer(model, und, rf, PureLRM(cpu(), an), opt)) rtol = 1e-9
            end
            @test reduce(vcat, value_and_derivatives.(pricer(model, und, rf, PureLRM(gpu(), an), smile))) ≈ reduce(vcat, value_and_derivatives.(pricer(model, und, rf, PureLRM(cpu(), an), smile))) rtol = 1e-9
        end
        # parameters with derivatives in the density computed on the device, and nested ForwardDiff duals there
        kou_σ(σ) = (KouProcess(σ, 5.0, 0.3, 30.0, 20.0), Underlying(100.0, 0.0))
        @test value_and_derivatives(pricer(kou_σ(hyper_of(0.2))..., rf, PureLRM(gpu(), an), eu)) ≈ value_and_derivatives(pricer(kou_σ(hyper_of(0.2))..., rf, PureLRM(cpu(), an), eu)) rtol = 1e-9
        fft_vibrato(x) = pricer(KouProcess(x[2], 5.0, 0.3, 30.0, 20.0), Underlying(x[1], 0.0), rf, Vibrato(gpu(; n = 5_000, steps = 4), an), eu)
        hess = ForwardDiff.hessian(fft_vibrato, [100.0, 0.2])
        @test hess[1, 1] ≈ fft_vibrato([hyper_of(100.0), 0.2]).epsilon12 rtol = 1e-9
        @test hess[2, 2] ≈ fft_vibrato([100.0, hyper_of(0.2)]).epsilon12 rtol = 1e-9
        @test hess[1, 2] ≈ fft_vibrato([hyper(100.0, 1.0, 0.0, 0.0), hyper(0.2, 0.0, 1.0, 0.0)]).epsilon12 rtol = 1e-9
        # CURAND paths, so against Lewis: worst relative errors over 6 seeds (value, delta, gamma)
        # 1.7e-2, 1.2e-2, 4.0e-3 on Kou, 1.3e-2, 9.0e-3, 2.5e-3 on NIG (50k paths, 4 steps)
        for model in (kou(hyper_of(100.0)), nig(hyper_of(100.0)))
            ref = value_and_derivatives(pricer(model..., rf, lewis, eu))
            @test all(abs.(value_and_derivatives(pricer(model..., rf, Vibrato(gpu(; n = 50_000, steps = 4), an), eu)) .- ref) .< [3.5e-2, 2.5e-2, 8e-3] .* abs.(ref))
        end
    end

    # American options: the regressions run on the host on values, the smoothed payoffs and the bridge vibrato on the
    # device, compared with the host on the same paths and laws.
    @testset "American options on the device" begin
        put = AmericanOption(1.0, 100.0, false)
        # the Black-Scholes bridge at one exercise date: an unbounded region and a bounded one, paths on both sides
        m = hyper.(log(100.0) .+ 0.2 .* randn(2_000), 1.0, 1.0, 0.0)
        W = hyper.(5.0 .+ rand(2_000), 0.3, 0.3, 0.01)
        s = hyper(0.03, 0.01, 0.01, 0.0)
        for region in ([(-Inf, log(95.0))], [(-Inf, log(90.0)), (log(98.0), log(99.0))], Tuple{Float64, Float64}[])
            host = VMC.bridge_step(W, m, s, region, put, 0.99, cpu())
            device = Array(VMC.bridge_step(CuArray(W), CuArray(m), s, region, put, 0.99, gpu()))
            # the second derivatives cancel terms of order 1 / s^2: ≤ 2.8e-14, 2.8e-12, 1.3e-10 apart (absolute)
            @test all(all(isapprox.(value_and_derivatives(x), value_and_derivatives(y); rtol = 1e-12, atol = 1e-9)) for (x, y) in zip(device, host))
        end
        # the frozen smoothed payoffs of a set of paths, each at its own column
        S = hyper.(100.0 .* exp.(0.2 .* randn(2_000, 5)), 1.0, 1.0, 0.0)
        paths = collect(1:3:2_000)
        cols = rand(1:5, length(paths))
        args = VMC.LRMInterfaceArguments(VMC.init_lrm_vec(VibratoMonteCarloAnalytic(), cpu(), S), put)
        f = FinancialFFT.density(kou(hyper_of(100.0))..., rf, FinancialMonteCarlo.with_mode(FFTDensityInverter(), FinancialMonteCarlo.CudaMode()), 0.1)
        device_laws = VMC.FrozenFFT(VMC.fft_step_law(f), VMC.value_law(f))
        host_f = FinancialFFT.adapt(Array, f)
        host_laws = VMC.FrozenFFT(VMC.fft_step_law(host_f), VMC.value_law(host_f))
        V = hyper.(0.04 .+ 0.01 .* rand(2_000, 5), 0.0, 0.0, 0.0)
        heston_laws(V) = VMC.FrozenHeston(hyper(0.02, 0.0, 0.0, 0.0), V, VMC.innermost_value.(V), 0.1)
        for (host_laws, device_laws, vb_mc) in ((host_laws, device_laws, VibratoMonteCarloAnalytic()), (heston_laws(V), heston_laws(CuArray(V)), gl)), values in (Val(true), Val(false))
            args = VMC.LRMInterfaceArguments(VMC.init_lrm_vec(vb_mc, cpu(), S), put)
            host_S = values isa Val{true} ? VMC.innermost_value.(S) : S
            host = VMC.step_payoffs(host_laws, values, host_S, paths, cols, args, cpu(), vb_mc)
            device = Array(VMC.step_payoffs(device_laws, values, CuArray(host_S), paths, cols, args, gpu(), vb_mc))
            @test all(all(isapprox.(parts(x), parts(y); rtol = 1e-12, atol = 1e-11)) for (x, y) in zip(device, host))
        end
        # the pricers, on CURAND paths: against the host pricer (BS, Heston) and, for a call without dividends, against the
        # European price (Kou). Kou: worst relative errors over 6 seeds 1.6e-2, 1.1e-2 (value, delta)
        for model in (bs(hyper_of(100.0)), heston(hyper_of(100.0)))
            device = pricer(model..., rf, Vibrato(gpu(; n = 20_000), gl), put)
            host = pricer(model..., rf, Vibrato(cpu(; n = 20_000), gl), put)
            @test abs(device.value / host.value - 1) < 3e-2
        end
        call = AmericanOption(1.0, 100.0, true)
        ref = value_and_derivatives(pricer(kou(hyper_of(100.0))..., rf, lewis, eu))
        res = value_and_derivatives(pricer(kou(hyper_of(100.0))..., rf, Vibrato(gpu(; n = 20_000, steps = 4), VibratoMonteCarloAnalytic()), call))
        @test all(abs.(res[1:2] .- ref[1:2]) .< [3.5e-2, 2.5e-2] .* abs.(ref[1:2]))
    end

    # PureLRM integrates one point: on the device too, the same integral as the host (≤ 1e-15 observed) with a quadrature,
    # against blsprice with CURAND inner samples. Heston goes through the FFT density.
    @testset "PureLRM on the device" begin
        for vb_mc in (gl, VibratoMonteCarloAnalytic(), VMC.VibratoMonteCarloGaussHermite(64)), opt in (eu, bin)
            @test value_and_derivatives(pricer(bs(hyper_of(100.0))..., rf, PureLRM(gpu(), vb_mc), opt)) ≈ value_and_derivatives(pricer(bs(hyper_of(100.0))..., rf, PureLRM(cpu(), vb_mc), opt)) rtol = 1e-12
        end
        @test reduce(vcat, value_and_derivatives.(pricer(bs(hyper_of(100.0))..., rf, PureLRM(gpu(), gl), smile))) ≈ reduce(vcat, value_and_derivatives.(pricer(bs(hyper_of(100.0))..., rf, PureLRM(cpu(), gl), smile))) rtol = 1e-12
        ref = blsprice(100.0, 100.0, 0.02, 1.0, 0.2, 0.0)
        @test abs(pricer(bs(100.0)..., rf, PureLRM(gpu(), VibratoMonteCarloStandard(100_000)), eu) / ref - 1) < 2e-2
        # Heston through its FFT density (the marginal at T), on the device: within 4.2e-10 of the host (the FFTs differ by
        # about 2e-15), and nested ForwardDiff duals there against hyper duals
        an = VibratoMonteCarloAnalytic()
        for opt in (eu, EuropeanOption(1.0, 120.0))
            @test value_and_derivatives(pricer(heston(hyper_of(100.0))..., rf, PureLRM(gpu(), an), opt)) ≈ value_and_derivatives(pricer(heston(hyper_of(100.0))..., rf, PureLRM(cpu(), an), opt)) rtol = 1e-8
        end
        heston_lrm(x) = pricer(HestonProcess(x[2], 0.2, 0.0, 0.2, 0.2, 0.2), Underlying(x[1], 0.0), rf, PureLRM(gpu(), an), eu)
        hess = ForwardDiff.hessian(heston_lrm, [100.0, 0.2])
        @test hess[1, 1] ≈ heston_lrm([hyper_of(100.0), 0.2]).epsilon12 rtol = 1e-9
        @test hess[2, 2] ≈ heston_lrm([100.0, hyper_of(0.2)]).epsilon12 rtol = 1e-9
    end
    # variance and confinter (#76) from paths on the device: on the host, as the prices, and within the Monte Carlo error of the
    # host's (other draws: the variance of 100 000 paths within 2% observed)
    @testset "error estimates, $name, $(nameof(typeof(sampling)))" for (name, model, method) in (("Black-Scholes", bs(100.0), mc -> Vibrato(mc, gl)), ("Kou, FFT density", kou(100.0), mc -> Vibrato(mc, VibratoMonteCarloAnalytic())), ("VG", var_gamma(100.0), mc -> VibratoSaltando(mc, gl))), sampling in (FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC()), opt in (eu, smile)
        device, host = variance(model..., rf, method(gpu(sampling)), opt), variance(model..., rf, method(cpu(sampling)), opt)
        @test typeof(device) == typeof(host)
        @test all(isapprox.(device, host; rtol = 0.05))
        intervals = [confinter(model..., rf, method(config), opt) for config in (gpu(sampling), cpu(sampling))]
        @test typeof(intervals[1]) == typeof(intervals[2])
        overlap((a, b), (c, d)) = abs(a + b - c - d) < b - a + d - c
        @test opt === smile ? all(overlap.(intervals...)) : overlap(intervals...)
    end
    # A Float32 VG or NIG draws its subordinator in Float32 on the device too (#89): Float32 out, the Float64 price within the
    # Monte Carlo error (other draws)
    @testset "Float32 VibratoSaltando on the device, $(nameof(typeof(model64)))" for (model32, model64) in ((VarianceGammaProcess(0.2f0, -0.15f0, 0.2f0), VarianceGammaProcess(0.2, -0.15, 0.2)), (NormalInverseGaussianProcess(0.2f0, -0.1f0, 0.2f0), NormalInverseGaussianProcess(0.2, -0.1, 0.2))), sampling in (FinancialMonteCarlo.StandardMC(), FinancialMonteCarlo.AntitheticMC())
        p32 = pricer(model32, Underlying(100.0f0, 0.0f0), ZeroRate(0.02f0), VibratoSaltando(gpu(sampling), gl), EuropeanOption(1.0f0, 100.0f0))
        @test p32 isa Float32
        @test p32 ≈ pricer(model64, Underlying(100.0, 0.0), rf, VibratoSaltando(gpu(sampling), gl), eu) rtol = 1e-2
    end
end
