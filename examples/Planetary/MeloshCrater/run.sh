python3 makeIC.py

N_BOUNDARY=$(python3 -c "import h5py; print(h5py.File('impact.hdf5')['Header'].attrs['BoundaryParticleMaxID'])")

../../../swift --hydro --external-gravity --threads=8 --limiter -P BoundaryParticles:boundary_particle_max_id:$N_BOUNDARY impact.yml
