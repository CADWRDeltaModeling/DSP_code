
# for ALT in slr-slr; do
for ALT in suisun-base suisun-suisun slr-base slr-slr; do
  cd /scratch/tomkovic/DSP_code/model/schism/roundtrip/$ALT/outputs
  echo $(pwd)
  echo "Processing Salinity outputs";
  mkdir -p tmp_dir;
  source ~/miniconda3/etc/profile.d/conda.sh
  conda activate itp_suxarray
  python ../../../../../scripts/post-processing/calculate_monthly_salt.py --sim_dir "../" --path_out2d "out2d_100.nc" --nc_path_pattern "depth_averaged_salinity_[0-9]*.nc" --target_dir "tmp_dir" --base_date 2015-02-18 --months 3,4,5,6,7,8,9,10,11,12 --chunks time:1440;
  cp ./tmp_dir/salinity_20150901-20150930.gr3 ../../../../../scripts/post-processing/data_out/schism_roundtrip/$ALT.salinity_20150901-20150930.gr3
  echo "Done with alterntaive. Shutting down"
done