/home/nico/code/toyns/build/src/run \
    --pressures "0., 2.5, 5, 7.5, 10." \
    --n_walkers 50 \
    --n_iterations 1000 \
    --latt_max 20 \
    --n_walklength 1000 \
    --swap_every=100000 \
    --save_walkers_every=100 \
    --potential_params="5.0,4.5,5.0,0.5,0.5,3.0,1.0,0.1" \
    --savepath="/home/nico/code/toyns/dump/runs/run1" \
    > output.txt