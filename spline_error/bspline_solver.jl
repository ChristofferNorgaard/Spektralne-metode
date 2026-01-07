using Pkg
Pkg.add(["SparseArrays", "LinearAlgebra", "DataFrames", "CSV", "QuadGK"])

using SparseArrays
using LinearAlgebra
using DataFrames
using CSV
using QuadGK

# ==============================================================================
# 1. ANALYTICAL REFERENCE
# ==============================================================================
alpha = 100.0
ic_func(x) = exp(-alpha * (x - 0.5)^2)
# Second derivative of Gaussian for consistent initialization
# f(x) = exp(-a(x-0.5)^2)
# f'(x) = -2a(x-0.5) f(x)
# f''(x) = (-2a + 4a^2(x-0.5)^2) f(x)
ic_func_dd(x) = (-2*alpha + 4*alpha^2 * (x - 0.5)^2) * ic_func(x)

function compute_sine_coeffs(n_modes)
    coeffs = Float64[]
    for n in 1:n_modes
        val, _ = quadgk(x -> ic_func(x) * sin(n * pi * x), 0, 1, rtol=1e-9)
        push!(coeffs, 2.0 * val)
    end
    return coeffs
end

function eval_analytical(x_vec, t, coeffs)
    res = zeros(length(x_vec))
    for (i, x) in enumerate(x_vec)
        val = 0.0
        for n in 1:length(coeffs)
            val += coeffs[n] * sin(n * pi * x) * exp(-(n*pi)^2 * t)
        end
        res[i] = val
    end
    return res
end

# Pre-compute reference coefficients
coeffs_ref = compute_sine_coeffs(100)

# ==============================================================================
# 2. CUBIC B-SPLINE SOLVER (Implicit Euler)
# ==============================================================================
function solve_bspline_implicit(N, dt, t_end)
    L = 1.0
    h = L / N
    
    # Unknowns: c_{-1}, c_0, ..., c_N, c_{N+1}
    num_coeffs = N + 3
    
    # --- Matrix Helpers ---
    # Mass Matrix weights (Value)
    m_minus, m_center, m_plus = 1.0/6.0, 4.0/6.0, 1.0/6.0
    # Stiffness Matrix weights (Second Derivative)
    d_minus, d_center, d_plus = 1.0/h^2, -2.0/h^2, 1.0/h^2
    
    # LHS Operator for Time Step: M - dt * D
    lhs_minus = m_minus - dt * d_minus
    lhs_center = m_center - dt * d_center
    lhs_plus = m_plus - dt * d_plus
    
    # --- BUILD MATRICES ---
    # We build:
    # 1. LHS_Mat: For time stepping (M - dt*D) with BCs
    # 2. RHS_Mat: For time stepping (M) with 0 at BC rows
    # 3. M_interp: For finding initial c vector
    
    # Sparse coordinate arrays
    I, J, V_LHS = Int[], Int[], Float64[] # For Time Stepping LHS
    I_rhs, J_rhs, V_rhs = Int[], Int[], Float64[] # For Time Stepping RHS
    I_ini, J_ini, V_ini = Int[], Int[], Float64[] # For Initial Interpolation
    
    # Row 1: Left BC (T(0) = 0)
    # c_{-1} + 4c_0 + c_1 = 0
    push!(I, 1); push!(J, 1); push!(V_LHS, 1.0)
    push!(I, 1); push!(J, 2); push!(V_LHS, 4.0)
    push!(I, 1); push!(J, 3); push!(V_LHS, 1.0)
    
    # Initial Matrix Row 1 (Same BC)
    push!(I_ini, 1); push!(J_ini, 1); push!(V_ini, 1.0)
    push!(I_ini, 1); push!(J_ini, 2); push!(V_ini, 4.0)
    push!(I_ini, 1); push!(J_ini, 3); push!(V_ini, 1.0)
    
    # Row N+3: Right BC (T(1) = 0)
    row_last = num_coeffs
    push!(I, row_last); push!(J, num_coeffs-2); push!(V_LHS, 1.0)
    push!(I, row_last); push!(J, num_coeffs-1); push!(V_LHS, 4.0)
    push!(I, row_last); push!(J, num_coeffs);   push!(V_LHS, 1.0)
    
    push!(I_ini, row_last); push!(J_ini, num_coeffs-2); push!(V_ini, 1.0)
    push!(I_ini, row_last); push!(J_ini, num_coeffs-1); push!(V_ini, 4.0)
    push!(I_ini, row_last); push!(J_ini, num_coeffs);   push!(V_ini, 1.0)
    
    # Loop over grid points i = 0 to N
    # Matrix Row index = i + 2
    for i in 0:N
        row = i + 2
        
        # Column indices for c_{i-1}, c_i, c_{i+1}
        c_prev, c_curr, c_next = i+1, i+2, i+3
        
        # --- Time Stepping Matrices ---
        # Apply Collocation at ALL points (0 to N).
        # Note: At i=0 and i=N, this PDE equation (T_t = T_xx) combined with T(0)=0 
        # effectively enforces T_xx = 0 (Zero Curvature) at boundaries.
        
        # LHS
        push!(I, row); push!(J, c_prev); push!(V_LHS, lhs_minus)
        push!(I, row); push!(J, c_curr); push!(V_LHS, lhs_center)
        push!(I, row); push!(J, c_next); push!(V_LHS, lhs_plus)
        
        # RHS (Mass Matrix only)
        push!(I_rhs, row); push!(J_rhs, c_prev); push!(V_rhs, m_minus)
        push!(I_rhs, row); push!(J_rhs, c_curr); push!(V_rhs, m_center)
        push!(I_rhs, row); push!(J_rhs, c_next); push!(V_rhs, m_plus)
        
        # --- Initial Interpolation Matrix ---
        # CRITICAL FIX:
        # At boundaries (i=0 and i=N), we cannot use Value Interpolation because
        # it duplicates the BC row (1, 4, 1).
        # We replace boundary rows with Second Derivative Interpolation.
        
        if i == 0 || i == N
            # Use Second Derivative operator [1/h^2, -2/h^2, 1/h^2]
            push!(I_ini, row); push!(J_ini, c_prev); push!(V_ini, d_minus)
            push!(I_ini, row); push!(J_ini, c_curr); push!(V_ini, d_center)
            push!(I_ini, row); push!(J_ini, c_next); push!(V_ini, d_plus)
        else
            # Interior: Standard Value Interpolation [1/6, 4/6, 1/6]
            push!(I_ini, row); push!(J_ini, c_prev); push!(V_ini, m_minus)
            push!(I_ini, row); push!(J_ini, c_curr); push!(V_ini, m_center)
            push!(I_ini, row); push!(J_ini, c_next); push!(V_ini, m_plus)
        end
    end
    
    # Assemble Matrices
    LHS_Mat = sparse(I, J, V_LHS, num_coeffs, num_coeffs)
    RHS_Mat = sparse(I_rhs, J_rhs, V_rhs, num_coeffs, num_coeffs)
    M_interp = sparse(I_ini, J_ini, V_ini, num_coeffs, num_coeffs)
    
    # Factorize LHS for speed
    LHS_Fact = lu(LHS_Mat)
    
    # --- SOLVE INITIAL CONDITION ---
    # Construct RHS vector 'b' for Interpolation
    b_vec = zeros(num_coeffs)
    x_grid = range(0, 1, length=N+1)
    
    # Row 1 and Last: BCs (0)
    b_vec[1] = 0.0
    b_vec[num_coeffs] = 0.0
    
    for i in 0:N
        row = i + 2
        if i == 0 || i == N
            # Boundary: Match Second Derivative
            b_vec[row] = ic_func_dd(x_grid[i+1])
        else
            # Interior: Match Value
            b_vec[row] = ic_func(x_grid[i+1])
        end
    end
    
    # Solve for initial coefficients
    c_vec = M_interp \ b_vec
    
    # --- TIME STEPPING ---
    n_steps = Int(round(t_end / dt))
    for _ in 1:n_steps
        # rhs = M * c_old
        rhs_val = RHS_Mat * c_vec
        # lhs * c_new = rhs
        c_vec = LHS_Fact \ rhs_val
    end
    
    # --- RECONSTRUCTION ---
    # T = M_standard * c
    # We can reuse RHS_Mat logic but applied to the final c_vec
    # Or just loop manually for clarity on physical grid 0..N
    T_final = zeros(N+1)
    for i in 0:N
        # T(x_i) = 1/6 c_{i-1} + 4/6 c_i + 1/6 c_{i+1}
        idx = i + 2 # index in c_vec
        T_final[i+1] = m_minus*c_vec[idx-1] + m_center*c_vec[idx] + m_plus*c_vec[idx+1]
    end
    
    return T_final, x_grid
end

# ==============================================================================
# 3. BENCHMARK
# ==============================================================================
results = DataFrame(N=Int[], dt=Float64[], error=Float64[], cpu_time=Float64[])

Ns = [16, 32, 64, 128, 256]
dts = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]
t_target = 0.5

println("Running Fixed Cubic B-Spline Solver...")

# Warmup call
solve_bspline_implicit(16, 1e-2, 0.02)

for N in Ns
    for dt in dts
        stats = @timed begin
            sol, x = solve_bspline_implicit(N, dt, t_target)
        end
        cpu_t = stats.time
        
        true_sol = eval_analytical(x, t_target, coeffs_ref)
        err = norm(sol - true_sol) / sqrt(length(sol))
        
        push!(results, (N, dt, err, cpu_t))
    end
end

CSV.write("bspline_data.csv", results)
println("Done.")
