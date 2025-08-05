
for ALT in suisun-base suisun-suisun slr-base slr-slr; do
  cd /scratch/tomkovic/DSP_code/model/schism/roundtrip/$ALT/outputs
  echo $(pwd)
  echo "Processing Salinity outputs";
  mkdir -p tmp_dir;  
  
  for f in ./tmp_dir/salinity_*.gr3; do
    cp "$f" ../../../../../scripts/post-processing/data_out/schism_roundtrip/"${ALT}.$(basename "$f")"
  done
  
  echo "Done with alterntaive. Shutting down"
done