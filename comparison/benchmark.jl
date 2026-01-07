using Pkg
Pkg.add(["FFTW", "SparseArrays", "LinearAlgebra", "DataFrames", "CSV", "QuadGK"])

using FFTW, SparseArrays, LinearAlgebra, DataFrames, CSV, QuadGK

# ==========================================
# 1. SETUP & ANALYTICAL REFERENCE
# ==========================================
alpha = 100.0
ic_func(x) = exp(-alpha * (x - 0.5)^2)
# Second derivative for Spline BCs
ic_func_dd(x) = (-2*alpha + 4*alpha^2 * (x - 0.5)^2) * ic_func(x)

# Pre-compute Reference (Sine Series)
function compute_ref_coeffs()
    coeffs = Float64[]
    for n in 1:150
        val, _ = quadgk(x -> ic_func(x) * sin(n * pi * x), 0, 1, rtol=1e-10)
        push!(coeffs, 2.0 * val)
    end
    return coeffs
end
const coeffs_ref = compute_ref_coeffs()

function get_true_sol(x, t)
    res = zeros(length(x))
    for (i, val) in enumerate(x)
        s = 0.0
        for n in 1:length(coeffs_ref)
            s += coeffs_ref[n] * sin(n * pi * val) * exp(-(n*pi)^2 * t)
        end
        res[i] = s
    end
    return res
end

# ==========================================
# 2. METHOD A: SPECTRAL (Explicit Euler)
# ==========================================
function solve_spectral(N, dt, t_end)
    L = 1.0; dx = L/N
    x = range(0, stop=L-dx, length=N)
    
    # Odd expansion
    f_ext = [ic_func.(x); -reverse(ic_func.(x))]
    T_hat = fft(f_ext)
    k = 2 * pi * fftfreq(2*N, 2*N/2.0)
    k_sq = k.^2
    
    n_steps = Int(round(t_end/dt))
    
    for _ in 1:n_steps
        T_hat .*= (1.0 .- k_sq .* dt)
        if any(isnan.(T_hat)) || any(abs.(T_hat) .> 1e5) return nothing, x end
    end
    
    return real(ifft(T_hat))[1:N], x
end

# ==========================================
# 3. METHOD B: B-SPLINES (Implicit Euler)
# ==========================================
function solve_spline(N, dt, t_end)
    L = 1.0; h = L/N
    num_coeffs = N + 3
    x_grid = range(0, 1, length=N+1)
    
    # Constants
    m_v = [1.0/6.0, 4.0/6.0, 1.0/6.0]      # Mass stencil
    d_v = [1.0/h^2, -2.0/h^2, 1.0/h^2]     # Diffusion stencil
    lhs_v = m_v .- dt .* d_v               # Implicit operator stencil
    
    # Vectors for Sparse Matrix Construction
    I, J, V = Int[], Int[], Float64[]      # LHS (Time Step)
    Ir, Jr, Vr = Int[], Int[], Float64[]   # RHS (Time Step)
    Ii, Ji, Vi = Int[], Int[], Float64[]   # Initial Interpolation
    
    # --- 1. Boundary Condition Rows (1 and N+3) ---
    # T(0)=0 implies 1*c_{-1} + 4*c_0 + 1*c_1 = 0
    for (r, offset) in [(1, 0), (num_coeffs, num_coeffs-3)]
        # LHS Matrix
        push!(I, r); push!(J, 1+offset); push!(V, 1.0)
        push!(I, r); push!(J, 2+offset); push!(V, 4.0)
        push!(I, r); push!(J, 3+offset); push!(V, 1.0)
        
        # Initial Interpolation Matrix (Fixing the previous typo here)
        push!(Ii, r); push!(Ji, 1+offset); push!(Vi, 1.0)
        push!(Ii, r); push!(Ji, 2+offset); push!(Vi, 4.0)
        push!(Ii, r); push!(Ji, 3+offset); push!(Vi, 1.0)
    end
    
    # --- 2. Interior & Collocation Rows ---
    for i in 0:N
        row = i + 2
        cols = [i+1, i+2, i+3]
        
        # Time Stepping Matrices (LHS & RHS)
        append!(I, fill(row, 3)); append!(J, cols); append!(V, lhs_v)
        append!(Ir, fill(row, 3)); append!(Jr, cols); append!(Vr, m_v)
        
        # Initial Interpolation Matrix
        # At boundaries (i=0, i=N), match Second Derivative instead of Value
        # to ensure the initial system is solvable.
        if i == 0 || i == N
            append!(Ii, fill(row, 3)); append!(Ji, cols); append!(Vi, d_v)
        else
            append!(Ii, fill(row, 3)); append!(Ji, cols); append!(Vi, m_v)
        end
    end
    
    LHS = sparse(I, J, V, num_coeffs, num_coeffs)
    RHS = sparse(Ir, Jr, Vr, num_coeffs, num_coeffs)
    M_init = sparse(Ii, Ji, Vi, num_coeffs, num_coeffs)
    
    # Factorize LHS for speed
    LHS_F = lu(LHS)
    
    # --- 3. Solve Initial Condition ---
    b = zeros(num_coeffs)
    b[1] = 0.0; b[end] = 0.0
    for i in 0:N
        # Match f''(x) at boundaries, f(x) in interior
        val = (i==0 || i==N) ? ic_func_dd(x_grid[i+1]) : ic_func(x_grid[i+1])
        b[i+2] = val
    end
    
    c = M_init \ b
    
    # --- 4. Time Stepping ---
    n_steps = Int(round(t_end/dt))
    for _ in 1:n_steps
        # Solve: LHS * c_new = RHS * c_old
        rhs_vec = RHS * c
        c = LHS_F \ rhs_vec
    end
    
    # --- 5. Reconstruct Result ---
    # We only need values at physical grid points 1..N (which are indices 1 to N in x_grid)
    # x_grid is 0..1 (N+1 points). We want 0..(1-dx) or 1..N?
    # The spectral solver returns N points [0, 1).
    # Let's return the interior points matching the spectral grid roughly.
    res = zeros(N)
    for k in 1:N
        # Grid point k corresponds to x_grid[k] (0-based index k-1)
        # i = k-1
        # matrix col indices: k, k+1, k+2
        # T = 1/6*c_prev + 4/6*c_curr + 1/6*c_next
        idx = k + 1
        res[k] = m_v[1]*c[idx-1] + m_v[2]*c[idx] + m_v[3]*c[idx+1]
    end
    
    return res, x_grid[1:N]
end

# ==========================================
# 4. RUN COMPARISON
# ==========================================
results = DataFrame(Method=String[], N=Int[], dt=Float64[], Error=Float64[], Time=Float64[])

Ns = [32, 64, 128, 256, 512]
dts = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
t_target = 0.5

println("Running Benchmarks...")

# Warmup
solve_spectral(32, 1e-3, 0.01)
solve_spline(32, 1e-3, 0.01)

for N in Ns
    for dt in dts
        
        # --- Spectral ---
        t_spec = @elapsed begin
            sol, x = solve_spectral(N, dt, t_target)
        end
        if isnothing(sol)
            push!(results, ("Spectral", N, dt, NaN, t_spec))
        else
            err = norm(sol - get_true_sol(x, t_target)) / sqrt(length(sol))
            push!(results, ("Spectral", N, dt, err, t_spec))
        end
        
        # --- Spline ---
        t_spline = @elapsed begin
            sol, x = solve_spline(N, dt, t_target)
        end
        err = norm(sol - get_true_sol(x, t_target)) / sqrt(length(sol))
        push!(results, ("Spline", N, dt, err, t_spline))
    end
end

CSV.write("comparison_results.csv", results)
println("Done! Data saved to comparison_results.csv")
