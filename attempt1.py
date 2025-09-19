import gdstk
import matplotlib.pyplot as plt
import numpy as np
import tidy3d as td
import tidy3d.web as web
lda0 = 0.637  # central wavelength
freq0 = td.C_0 / lda0  # central frequency

ldas = np.linspace(0.6, 0.65, 51)  # wavelength range of interest
freqs = td.C_0 / ldas  # frequency range of interest

fwidth = 0.5 * (np.max(freqs) - np.min(freqs))  # width of the source frequency
n_diam = 2.41  # refractive index of diamond
n_sin = 2.029  # refractive index of SiN
n_sio2 = 1.45   # refractive index of SiO2

# define medium
Diam = td.Medium(permittivity=n_diam**2)
SiN = td.Medium(permittivity=n_sin**2)
SiO2 = td.Medium(permittivity=n_sio2**2)
taper_l = 25  # Taper length.
taper_w_in = 0.19  # Taper tip width.
taper_w_out = 0.6  # Taper output width.
taper_t = 0.22  # Taper thickness.

w_sin = 0.9 # width of SiN waveguide
t_sin = 0.25 # thickness of SiN waveguide

s_taper_l = 25  # SiN Taper length.
s_taper_w_in = 0.49  # SiN Taper tip width.
s_taper_w_out = 0.9  # SiN Taper output width.
s_taper_t = 0.25  # SiN Taper thickness.

gap = 0.345   # gap between two waveguides
# Extra space around the taper at x,y directions.
pad_x = 2 * lda0
pad_y = 2 * lda0

# Wavelength and frequency values.
run_time = 30 / fwidth

# Large number to be used in replacement of td.inf when necessary.
inf_eff = 1e3
def straight_waveguide(x0, y0, z0, x1, y1, wg_width, wg_thickness, medium, sidewall_angle=0):
    """
    This function defines a straight strip waveguide and returns the tidy3d structure of it.

    Parameters
    ----------
    x0: x coordinate of the waveguide starting position (um)
    y0: y coordinate of the waveguide starting position (um)
    z0: z coordinate of the waveguide starting position (um)
    x1: x coordinate of the waveguide end position (um)
    y1: y coordinate of the waveguide end position (um)
    wg_width: width of the waveguide (um)
    wg_thickness: thickness of the waveguide (um)
    medium: medium of the waveguide
    sidewall_angle: side wall angle of the waveguide (rad)
    """

    cell = gdstk.Cell("waveguide")  # define a gds cell

    path = gdstk.RobustPath((x0, y0), wg_width, layer=1, datatype=0)  # define a path
    path.segment((x1, y1))

    cell.add(path)  # add path to the cell

    # define geometry from the gds cell
    wg_geo = td.PolySlab.from_gds(
        cell,
        gds_layer=1,
        axis=2,
        slab_bounds=(z0 - wg_thickness / 2, z0 + wg_thickness / 2),
        sidewall_angle=sidewall_angle,
    )

    # define tidy3d structure of the bend
    wg = td.Structure(geometry=wg_geo[0], medium=medium)

    return wg
# List of inverted tapers names.
#tap_names = ["linear", "quadratic", "exponential"]
tap_names = ["quadratic"]

def get_taper(
    taper_shape="linear",
    init_coord=[pad_x, taper_w_in / 2],
    end_coord=[pad_x + taper_l, taper_w_out / 2],
):
    """Return a polygon composed of the taper vertices given the desired shape."""

    x0 = init_coord[0]
    x1 = end_coord[0]
    y0 = init_coord[1]
    y1 = end_coord[1]
    x = np.linspace(x0, x1, 41)

    tap_name = "linear_tap"
    if taper_shape == "quadratic":
        alpha = ((x - x0) / (x1 - x0)) ** 2
        tap_name = "quadratic_tap"
    elif taper_shape == "exponential":
        alpha = np.expm1((x - x0) / (x1 - x0)) / np.expm1(1)
        tap_name = "exponential_tap"
    elif taper_shape == "linear":
        alpha = (x - x0) / (x1 - x0)
    else:
        print(
            "taper_shape is neither 'linear', 'quadratic', or 'exponential'!\n"
            + "Linear taper shape returned!"
        )
        alpha = (x - x0) / (x1 - x0)

    y = y0 + alpha * (y1 - y0)
    upper_bound = [[xv, yv] for xv, yv in zip(x, y)] + [[inf_eff, y1]]
    lower_bound = [[inf_eff, -y1]] + [[xv, -yv] for xv, yv in zip(x[::-1], y[::-1])]
    taper_polygon = upper_bound + lower_bound

    # Inverted taper structure using a PolySlab.
    taper = td.Structure(
        geometry=td.PolySlab(
            vertices=taper_polygon, axis=2, slab_bounds=(-taper_t / 2 - gap, taper_t / 2 - gap)
        ),
        medium=Diam,
        name=tap_name,
    )
    return taper
s_tap_names = ["s_quadratic"]

def get_s_taper(
    s_taper_shape="linear",
    s_init_coord=[-inf_eff, s_taper_w_out / 2],
    s_end_coord=[s_taper_l - pad_x, s_taper_w_in / 2],
):
    """Return a polygon composed of the taper vertices given the desired shape."""

    # s_x0 = s_init_coord[0]
    # s_x1 = s_end_coord[0]
    # s_y0 = s_init_coord[1]
    # s_y1 = s_end_coord[1]
    s_x0 = pad_x
    s_x1 = 25
    s_y0 = s_taper_w_out/2
    s_y1 = s_taper_w_in/2
    s_x = np.linspace(s_x0, s_x1, 41)

    s_tap_name = "linear_tap"
    if s_taper_shape == "s_quadratic":
        s_alpha = ((s_x - s_x0) / (s_x1 - s_x0)) ** 2
        s_tap_name = "s_quadratic_tap"
    elif s_taper_shape == "exponential":
        s_alpha = np.expm1((s_x - s_x0) / (s_x1 - s_x0)) / np.expm1(1)
        s_tap_name = "exponential_tap"
    elif s_taper_shape == "linear":
        s_alpha = (s_x - s_x0) / (s_x1 - s_x0)
    else:
        print(
            "taper_shape is neither 'linear', 's_quadratic', or 'exponential'!\n"
            + "Linear taper shape returned!"
        )
        s_alpha = (s_x - s_x0) / (s_x1 - s_x0)

    s_y = s_y0 + s_alpha * (s_y1 - s_y0)
    s_upper_bound = [[xv, yv] for xv, yv in zip(s_x, s_y)] + [[25, s_y1]]
    s_lower_bound = [[25, -s_y1]] + [[xv, -yv] for xv, yv in zip(s_x[::-1], s_y[::-1])]
    s_taper_polygon = s_upper_bound + s_lower_bound

    # Inverted taper structure using a PolySlab.
    s_taper = td.Structure(
        geometry=td.PolySlab(
            vertices=s_taper_polygon, axis=2, slab_bounds=(-s_taper_t / 2, s_taper_t / 2)
        ),
        medium=SiN,
        name=s_tap_name,
    )
    return s_taper

def get_simulations(
    tap_length=taper_l,
    tap_w_in=taper_w_in,
    tap_w_out=taper_w_out,
    tap_t=taper_t,
    tap_names=tap_names,
):
    """Return a dict of simulation objects for the content of 'tap_names'."""

    Lx = tap_length + 2 * pad_x
    Ly = tap_w_out + 2 * pad_y
    Lz = 3.0

    # Field monitor to visualize the fields throughout the length of the taper.
    field_monitor_xy = td.FieldMonitor(
        center=(Lx / 2, 0, 0),
        size=(Lx, Ly, 0),
        freqs=[freq0],
        name="field_xy",
    )

    # Field monitor to visualize the Gaussian input fields.
    field_input = td.FieldMonitor(
        center=(pad_x/2, 0, 0),
        size=(0, Ly, Lz),
        freqs=[freq0],
        name="field_input",
    )

    # Field monitor to visualize the fields at the middle of taper.
    field_middle = td.FieldMonitor(
        center=(tap_length / 2, 0, 0),
        size=(0, Ly, Lz),
        freqs=[freq0],
        name="field_middle",
    )

    # Field monitor to visualize the fields at the output waveguide.
    field_output = td.FieldMonitor(
        center=(Lx - pad_x / 2, 0, 0),
        size=(0, Ly, Lz),
        freqs=[freq0],
        name="field_output",
    )

    # Mode monitor to get the power coupled into the fundamental TE mode.
    mode_spec_diam = td.ModeSpec(num_modes=1, target_neff=n_diam)
    mode_monitor_diam = td.ModeMonitor(
        center=(Lx - pad_x / 2, 0, 0),
        size=(0, Ly, Lz),
        freqs=freqs,
        mode_spec=mode_spec_diam,
        name="mode_0",
    )

    mode_spec_sin = td.ModeSpec(num_modes=1, target_neff=n_sin)
    mode_source_sin = td.ModeSource(
        center=(pad_x/4, 0, taper_t/2 - t_sin/2 - gap),
        size=(0, 3*w_sin, 6*t_sin),
        source_time=td.GaussianPulse(freq0=freq0, fwidth=fwidth),
        direction="+",
        mode_spec=mode_spec_sin,
        mode_index=0,
    )

    # SiN waveguide
    waveguide = straight_waveguide(
    x0=-inf_eff,
    y0=0,
    z0=0,
    x1=pad_x,
    y1=0,
    wg_width=w_sin,
    wg_thickness=t_sin,
    medium=SiN,
    sidewall_angle=0,
)

    # Simulation definition
    sim_tap = []
    for t_name in tap_names:
        taper_poly = get_taper(
            t_name,
            init_coord=[pad_x, tap_w_in / 2],
            end_coord=[Lx - pad_x, tap_w_out / 2],
        )
    for s_t_name in s_tap_names:
        s_taper_poly = get_s_taper(
            s_t_name,
            s_init_coord=[-inf_eff, s_taper_w_out / 2],
            s_end_coord=[Lx - pad_x, s_taper_w_in / 2],
        )    

        sim_tap.append(
            td.Simulation(
                center=(Lx / 2, 0, 0),
                size=(Lx, Ly, Lz),
                medium=SiO2,
                grid_spec=td.GridSpec.auto(min_steps_per_wvl=15, wavelength=lda0),
                structures=[taper_poly, s_taper_poly, waveguide],
                sources=[mode_source_sin],
                normalize_index=0,
                monitors=[field_monitor_xy, field_input, field_middle, field_output, mode_monitor_diam],
                boundary_spec=td.BoundarySpec.all_sides(boundary=td.PML(num_layers=20)),
                symmetry=(0, -1, 0),
                run_time=run_time,
            )
        )
    sims = dict(zip(tap_names, sim_tap))
    return sims
# Get the list of simulation objects.
sim_tap = get_simulations(tap_length=taper_l)
# Structure visualization.
fig, axs = plt.subplots(2, 1, tight_layout=True, figsize=(12, 4))

#sim_s.plot_structures(y=0, ax=axs)
sim_tap["quadratic"].plot(z=0, ax=axs[0])
sim_tap["quadratic"].plot(y=0, ax=axs[1])
#axs.set_xlim(0, 2 * pad_x + taper_l)
#axs.set_ylim(-1.5 * taper_w_out / 2, 1.5 * taper_w_out / 2)
#axs.set_aspect("auto")  # Used to better visualize the shapes.
#axs.set_title("quadratic")
plt.show()
sim_data = web.run(
    simulation=sim_tap["quadratic"], task_name="attempt1", path="data/simulation_data.hdf5"
)
fig, axs = plt.subplots(1, 1, tight_layout=True, figsize=(10, 3))
sim_data.plot_field(field_monitor_name="field_xy", field_name="E", val="abs", ax=axs)
plt.show()
fig, axs = plt.subplots(1, 3, tight_layout=False, figsize=(12, 3))
sim_data.plot_field(field_monitor_name="field_input", field_name="E", val="abs", ax=axs[0])
sim_data.plot_field(field_monitor_name="field_middle", field_name="E", val="abs", ax=axs[1])
sim_data.plot_field(field_monitor_name="field_output", field_name="E", val="abs", ax=axs[2])
plt.show()
mode_amps = sim_data["mode_0"]
coeffs_f = mode_amps.amps.sel(direction="+")
power_0 = np.abs(coeffs_f.sel(mode_index=0)) ** 2
power_0_db = 10 * np.log10(power_0)
fig, ax1 = plt.subplots(1, figsize=(8, 4))
ax1.plot(
        ldas,
        power_0_db,
        color='red',
        linestyle="solid",
        linewidth=1.0,
)
ax1.set_xlabel("Wavelength")
ax1.set_ylabel("Power Transmitted (dB)")