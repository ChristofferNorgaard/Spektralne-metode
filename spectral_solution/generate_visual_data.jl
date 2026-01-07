using FFTW
using DataFrames
using CSV

# ==========================================
# CONFIGURATION
# ==========================================
N = 256                 # High resolution for smooth curves
t_max = 0.05            # End time (Gaussian decays enough by here)
n_snapshots = 50        # Number of lines to plot (colors)
L = 1.0

# Generate time points
t_values = range(0, t_max, length=n_snapshots)
dx = L / N
x = range(0, stop=L-dx, length=N)

# Initial Condition: Gaussian centered at 0.5
# We define it as a function so we can apply it easily
ic_func(val) = exp(-100 * (val - 0.5)^2)
T_initial = ic_func.(x)

# Placeholder for final data
final_df = DataFrame()

# ==========================================
# CASE 1: PERIODIC
# ==========================================
println("Simulating Periodic Case...")

# 1. FFT
T_hat_0 = fft(T_initial)

# 2. Wavenumbers for Periodic (L=1)
k = 2 * pi * fftfreq(N, N/L)

# 3. Generate Snapshots
for t in t_values
    # Exact Spectral Solution: T(t) = T(0) * e^(-k^2 t)
    T_hat_t = T_hat_0 .* exp.(- (k.^2) * t)
    T_real = real(ifft(T_hat_t))
    
    # Add to DataFrame
    temp_df = DataFrame(
        time = fill(t, N),
        epsilon = x,
        temperature = T_real,
        bc = fill("Periodic", N)
    )
    append!(final_df, temp_df)
end

# ==========================================
# CASE 2: DIRICHLET (Odd Expansion)
# ==========================================
println("Simulating Dirichlet Case...")

# 1. Create Odd Expansion (Domain size becomes 2L)
# [Gaussian, -Gaussian_Reversed]
T_extended = [T_initial; -reverse(T_initial)]
N_ext = length(T_extended)
L_ext = 2.0

# 2. FFT on extended domain
T_hat_0 = fft(T_extended)

# 3. Wavenumbers for Extended Domain (L=2)
k = 2 * pi * fftfreq(N_ext, N_ext/L_ext)

# 4. Generate Snapshots
for t in t_values
    T_hat_t = T_hat_0 .* exp.(- (k.^2) * t)
    T_real_ext = real(ifft(T_hat_t))
    
    # Crop back to physical domain [0, 1]
    T_real = T_real_ext[1:N]
    
    # Add to DataFrame
    temp_df = DataFrame(
        time = fill(t, N),
        epsilon = x,
        temperature = T_real,
        bc = fill("Dirichlet", N)
    )
    append!(final_df, temp_df)
end

# ==========================================
# SAVE
# ==========================================
output_filename = "diffusion_visual.csv"
CSV.write(output_filename, final_df)
println("Success! Generated $output_filename")
