import numpy as np
from scipy.constants import liter, bar, atm, psi, milli
from scipy import interpolate
from matplotlib import pyplot as plt
from hyram.phys import Source, Fluid, Orifice
from hyram.utilities import misc_utils
from CoolProp.CoolProp import PropsSI


# Set up parameters
pressure = 16e5  # 200e5 + atm  # Pa...Table 1 of above source
orifice_diameter = 0.1  # m...Table 1 of above source
discharge_coeff = 1  # ...Table 1 of above source
tank_volume = 10200  # m^3...Table 1 of above source
rel_species = "CO2"

rho = PropsSI("D", "P", pressure, "Q", 0.0377, rel_species)
fluid = Fluid(species=rel_species, P=pressure, rho=rho)


orifice = Orifice(orifice_diameter, discharge_coeff)
source = Source(tank_volume, fluid, phase="gas")
calc_flowrate, _, calc_time, sol = source.empty(orifice, t_empty=1000)

fig = source.plot_time_to_empty()
fig.tight_layout()

plt.legend(loc="best")
plt.tight_layout()
plt.show()

print(sol[0, 0] - sol[0, -1])  # Final mass in tank
