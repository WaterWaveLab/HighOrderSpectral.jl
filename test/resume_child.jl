# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# A fresh Julia process has no access to the original plans or stage storage.
using HighOrderSpectral, HDF5

for path in readdir(only(ARGS);join=true)
    endswith(path,".h5") || continue
    checkpoint = load_state(path)
    p,u = checkpoint.problem,checkpoint.state
    run = evolve!(u,p,checkpoint.attributes.restart)
    save_state(path*".finished",p,u;time=run.time,accepted=run.accepted,rejected=run.rejected)
end
