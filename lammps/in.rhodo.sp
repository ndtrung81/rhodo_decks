# Single-point energies and forces for the in.rhodo system (reference for the other codes).
# No SHAKE here, so every bond and angle term is counted. ACC = PPPM accuracy.
variable        ACC index 1e-7
units           real
atom_style      full
bond_style      harmonic
angle_style     charmm
dihedral_style  charmm
improper_style  harmonic
pair_style      lj/charmm/coul/long 8.0 10.0
pair_modify     mix arithmetic table 0
kspace_style    pppm ${ACC}
read_data       data.rhodo
special_bonds   charmm
thermo_style    custom step ebond eangle edihed eimp evdwl ecoul elong pe press
thermo_modify   format float %.8f
timestep        2.0
run             0
write_dump      all custom forces_${ACC}.dump id fx fy fz modify sort id format float %.10g
