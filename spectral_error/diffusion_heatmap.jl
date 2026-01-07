using Pkg
Pkg.add(["FFTW", "DataFrames", "CSV", "LinearAlgebra", "QuadGK"])

using FFTW
using DataFrames
using CSV
using LinearAlgebra
using QuadGK

# ==============================================================================
# 1. PROBLEM DEFINITION
# ==============================================================================
alpha = 100.0
# Gaussian centered at 0.5
ic_func(x) = exp(-alpha * (x - 0.5)^2)

# ==============================================================================
# 2. ANALYTICAL SOLVER ENGINE (INTEGRALS)
# ==============================================================================

# A. Dirichlet (Sine Series)
# T(x,t) = Sum [ An * sin(n*pi*x) * exp(-(n*pi)^2 * t) ]
# An = 2 * Integral(f(x) * sin(n*pi*x) dx)
function compute_dirichlet_coeffs(n_modes)
    coeffs = Float64[]
    for n in 1:n_modes
        val, _ = quadgk(x -> ic_func(x) * sin(n * pi * x), 0, 1, rtol=1e-9)
        push!(coeffs, 2.0 * val)
    end
    return coeffs
end

function eval_dirichlet(x_grid, t, coeffs)
    res = zeros(length(x_grid))
    for (i, x) in enumerate(x_grid)
        sum_val = 0.0
        for n in 1:length(coeffs)
            decay = exp(-(n * pi)^2 * t)
            sum_val += coeffs[n] * sin(n * pi * x) * decay
        end
        res[i] = sum_val
    end
    return res
end

# B. Periodic (Fourier Series)
# T(x,t) = Sum [ Ck * exp(i*2*pi*k*x) * exp(-(2*pi*k)^2 * t) ]
# Ck = Integral(f(x) * exp(-i*2*pi*k*x) dx)
function compute_periodic_coeffs(n_modes)
    # Store coefficients as a Dictionary: k => value
    coeffs = Dict{Int, ComplexF64}()
    
    # k=0 (Mean)
    val0, _ = quadgk(x -> ic_func(x), 0, 1, rtol=1e-9)
    coeffs[0] = val0 + 0.0im
    
    for k in 1:n_modes
        # Positive k
        val_p, _ = quadgk(x -> ic_func(x) * exp(-im * 2 * pi * k * x), 0, 1, rtol=1e-9)
        coeffs[k] = val_p
        
        # Negative k
        val_n, _ = quadgk(x -> ic_func(x) * exp(-im * 2 * pi * (-k) * x), 0, 1, rtol=1e-9)
        coeffs[-k] = val_n
    end
    return coeffs
end

function eval_periodic(x_grid, t, coeffs)
    res = zeros(ComplexF64, length(x_grid))
    for (i, x) in enumerate(x_grid)
        sum_val = 0.0 + 0.0im
        for (k, ck) in coeffs
            decay = exp(-(2 * pi * k)^2 * t)
            sum_val += ck * exp(im * 2 * pi * k * x) * decay
        end
        res[i] = sum_val
    end
    return real(res)
end

# ==============================================================================
# 3. PRE-COMPUTE ANALYTICAL COEFFICIENTS
# ==============================================================================
println("Pre-computing analytical integrals (First 100 modes)...")
coeffs_dir = compute_dirichlet_coeffs(100)
coeffs_per = compute_periodic_coeffs(100)

# ==============================================================================
# 4. NUMERICAL SOLVER (EULER)
# ==============================================================================
function run_euler(N, dt, t_end, bc_type)
    L = 1.0
    dx = L/N
    
    # 1. Setup Grid & Expansion
    if bc_type == :dirichlet
        x = range(0, stop=L-dx, length=N)
        f_phys = ic_func.(x)
        f_ext = [f_phys; -reverse(f_phys)] # Odd expansion
        L_comp = 2.0
    else # periodic
        x = range(0, stop=L-dx, length=N)
        f_ext = ic_func.(x)
        L_comp = 1.0
    end
    
    # 2. FFT
    T_hat = fft(f_ext)
    N_comp = length(T_hat)
    k_vec = 2 * pi * fftfreq(N_comp, N_comp/L_comp)
    k_sq = k_vec.^2
    
    # 3. Time Stepping
    n_steps = Int(round(t_end/dt))
    
    for _ in 1:n_steps
        # Euler Step: u(n+1) = u(n) * (1 - k^2 dt)
        T_hat .*= (1.0 .- k_sq .* dt)
        
        # Instability Check
        if any(isnan.(T_hat)) || any(abs.(T_hat) .> 1e10)
            return nothing, x
        end
    end
    
    # 4. Return to Real Space
    res_ext = real(ifft(T_hat))
    
    if bc_type == :dirichlet
        return res_ext[1:N], x
    else
        return res_ext, x
    end
end

# ==============================================================================
# 5. BENCHMARK LOOP
# ==============================================================================
results = DataFrame(N=Int[], dt=Float64[], error=Float64[], cpu_time=Float64[], bc=String[])

# Parameters
Ns = [32, 64, 128, 256]
dts = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
t_target = 0.5 # Time to compare solutions

println("Starting benchmark loop...")

for bc in [:dirichlet, :periodic]
    bc_name = bc == :dirichlet ? "Dirichlet" : "Periodic"
    
    for N in Ns
        for dt in dts
            
            # --- A. Measure Execution Time ---
            # We wrap in @timed to get seconds
            stats = @timed begin
                num_sol, x_grid = run_euler(N, dt, t_target, bc)
            end
            cpu_t = stats.time
            
            # --- B. Calculate Error vs Analytical ---
            if isnothing(num_sol)
                # Simulation exploded
                err = NaN
            else
                # Reconstruct True Solution on the exact same x_grid
                if bc == :dirichlet
                    true_sol = eval_dirichlet(x_grid, t_target, coeffs_dir)
                else
                    true_sol = eval_periodic(x_grid, t_target, coeffs_per)
                end
                
                # RMSE Error
                err = norm(num_sol - true_sol) / sqrt(N)
            end
            
            push!(results, (N, dt, err, cpu_t, bc_name))
        end
    end
end

CSV.write("full_analysis_data.csv", results)
println("Analysis complete. Data saved.")
