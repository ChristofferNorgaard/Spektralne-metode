{
  description = "R with rgl, ggplot2, rayshader and Julia development environment";

  inputs = {
    nixpkgs.url = "github:NixOS/nixpkgs/nixos-unstable";
    flake-utils.url = "github:numtide/flake-utils";
  };

  outputs = { self, nixpkgs, flake-utils }:
    flake-utils.lib.eachDefaultSystem (system:
      let
        pkgs = nixpkgs.legacyPackages.${system};
        
        # R with required packages
        rWithPackages = pkgs.rWrapper.override {
          packages = with pkgs.rPackages; [
            ggplot2
            rgl
            rayshader
            # Additional useful packages for 3D visualization
            magick
            gifski
            png
            jpeg
            # Data manipulation packages that work well with rayshader
            dplyr
            tidyr
            scales
            showtext
            Cairo
          ];
        };

      in
      {
        devShells.default = pkgs.mkShell {
          buildInputs = [
            rWithPackages
            pkgs.julia-bin
            
            # Graphics libraries needed for rgl on Wayland
            pkgs.libGL
            pkgs.libGLU
            pkgs.xorg.libX11
            pkgs.xorg.libXext
            pkgs.xorg.libXrandr
            pkgs.xorg.libXi
            pkgs.mesa
            
            # Wayland support
            pkgs.wayland
            pkgs.wayland-protocols
            pkgs.libxkbcommon
            
            # Additional dependencies for rendering
            pkgs.freetype
            pkgs.libpng
            pkgs.libjpeg
            pkgs.ffmpeg
            
            # Build tools that might be needed
            pkgs.pkg-config
            pkgs.cmake
            pkgs.gcc
          ];

          shellHook = ''
            # Set up Wayland environment for rgl
            export WAYLAND_DISPLAY="wayland-1"
            export XDG_RUNTIME_DIR="''${XDG_RUNTIME_DIR:-/run/user/$(id -u)}"
            export QT_QPA_PLATFORM=wayland
            export GDK_BACKEND=wayland
            export SDL_VIDEODRIVER=wayland
            export CLUTTER_BACKEND=wayland
            
            # XWayland fallback support (rgl might need this)
            export _JAVA_AWT_WM_NONREPARENTING=1
            
            # OpenGL rendering settings
            export LIBGL_ALWAYS_SOFTWARE=0
            export __GLX_VENDOR_LIBRARY_NAME=mesa
            
            # Julia depot path (optional, for package management)
            export JULIA_DEPOT_PATH="''${PWD}/.julia:''${JULIA_DEPOT_PATH}"
            
            echo "======================================"
            echo "R + Julia Development Environment"
            echo "======================================"
            echo "R version: $(R --version | head -n1)"
            echo "Julia version: $(julia --version)"
            echo ""
            echo "R packages installed:"
            echo "  - ggplot2, rgl, rayshader"
            echo "  - magick, av, gifski (for animations)"
            echo ""
            echo "Environment configured for Wayland/Hyperland"
            echo "======================================"
          '';

          # Additional environment variables for R
          R_LIBS_USER = "./R_libs";
        };
      }
    );
}
