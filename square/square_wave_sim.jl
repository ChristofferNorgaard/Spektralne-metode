using Pkg
Pkg.add(["FFTW", "SparseArrays", "LinearAlgebra", "DataFrames", "CSV"])

using FFTW, SparseArrays, LinearAlgebra, DataFrames, CSV

# ==========================================
# 1. SQUARE WAVE INITIAL CONDITION
# ==========================================
function ic_square(x)
    return (x >= 0.25 && x <= 0.75) ? 1.0 : 0.0
end

# Derivative is technically undefined (Dirac), but for Spline BCs 
# where T=0 at boundaries 0 and 1, we can assume curvature is 0 at boundaries.
ic_square_dd(x) = 0.0 

# ==========================================
# 2. SPECTRAL SOLVER (Dirichlet/Sine)
# ==========================================
function run_spectral_step(N, dt, current_t)
    L = 1.0; dx = L/N
    x = range(0, stop=L-dx, length=N)
    
    # Initial setup
    f_ext = [ic_square.(x); -reverse(ic_square.(x))] # Odd expansion
    T_hat = fft(f_ext)
    k = 2 * pi * fftfreq(2*N, 2*N/2.0)
    k_sq = k.^2
    
    # Exact evolution: T_hat(t) = T_hat(0) * exp(-k^2 * t)
    T_hat .*= exp.(-k_sq * current_t)
    
    # Return to real space
    sol = real(ifft(T_hat))[1:N]
    return sol, x
end

# ==========================================
# 3. B-SPLINE SOLVER (Implicit Euler)
# ==========================================
function run_spline_step(N, dt, current_t)
    # Note: Implicit Euler cannot jump to time T. It must step there.
    L = 1.0; h = L/N
    num_coeffs = N + 3
    x_grid = range(0, 1, length=N+1)
    
    # Matrices
    m_v = [1.0/6.0, 4.0/6.0, 1.0/6.0]
    d_v = [1.0/h^2, -2.0/h^2, 1.0/h^2]
    lhs_v = m_v .- dt .* d_v
    
    I, J, V = Int[], Int[], Float64[]
    Ir, Jr, Vr = Int[], Int[], Float64[]
    Ii, Ji, Vi = Int[], Int[], Float64[]
    
    # BC Rows (1 and N+3)
    for (r, offset) in [(1, 0), (num_coeffs, num_coeffs-3)]
        push!(I, r); push!(J, 1+offset); push!(V, 1.0)
        push!(I, r); push!(J, 2+offset); push!(V, 4.0)
        push!(I, r); push!(J, 3+offset); push!(V, 1.0)
        
        push!(Ii, r); push!(Ji, 1+offset); push!(Vi, 1.0)
        push!(Ii, r); push!(Ji, 2+offset); push!(Vi, 4.0)
        push!(Ii, r); push!(Ji, 3+offset); push!(Vi, 1.0)
    end
    
    # Interior
    for i in 0:N
        row = i + 2
        cols = [i+1, i+2, i+3]
        append!(I, fill(row, 3)); append!(J, cols); append!(V, lhs_v)
        append!(Ir, fill(row, 3)); append!(Jr, cols); append!(Vr, m_v)
        if i == 0 || i == N
            append!(Ii, fill(row, 3)); append!(Ji, cols); append!(Vi, d_v)
        else
            append!(Ii, fill(row, 3)); append!(Ji, cols); append!(Vi, m_v)
        end
    end
    
    LHS = sparse(I, J, V, num_coeffs, num_coeffs)
    RHS = sparse(Ir, Jr, Vr, num_coeffs, num_coeffs)
    M_init = sparse(Ii, Ji, Vi, num_coeffs, num_coeffs)
    LHS_F = lu(LHS)
    
    # Init Solve
    b = zeros(num_coeffs)
    b[1]=0.0; b[end]=0.0
    for i in 0:N
        # Use simple interpolation for square wave
        b[i+2] = ic_square(x_grid[i+1])
    end
    c = M_init \ b
    
    # Time Stepping
    n_steps = Int(round(current_t / dt))
    for _ in 1:n_steps
        c = LHS_F \ (RHS * c)
    end
    
    # Reconstruct
    res = zeros(N)
    for k in 1:N
        idx = k + 1
        res[k] = m_v[1]*c[idx-1] + m_v[2]*c[idx] + m_v[3]*c[idx+1]
    end
    return res, x_grid[1:N]
end

# ==========================================
# 4. GENERATE DATA
# ==========================================
results = DataFrame(epsilon=Float64[], temperature=Float64[], time=Float64[], method=String[])

N = 128
times = [0.0, 0.001, 0.005, 0.02, 0.05]
dt_spline = 0.0001 # Small dt for spline to get accurate shape

println("Simulating Square Wave...")

for t in times
    # 1. Spectral (Exact Time Evolution)
    # We use a very small dt just for the function signature, but the spectral logic uses exact 't'
    sol_spec, x_spec = run_spectral_step(N, 0.0, t)
    
    # 2. Spline (Stepping)
    if t == 0.0
        # Just reconstruct IC
        sol_spline, x_spline = run_spline_step(N, dt_spline, 0.0) 
    else
        sol_spline, x_spline = run_spline_step(N, dt_spline, t)
    end
    
    # Save Spectral
    for i in 1:length(x_spec)
        push!(results, (x_spec[i], sol_spec[i], t, "Spectral"))
    end
    
    # Save Spline
    for i in 1:length(x_spline)
        push!(results, (x_spline[i], sol_spline[i], t, "B-Splines"))
    end
end

CSV.write("square_wave_data.csv", results)
println("Data saved.")
