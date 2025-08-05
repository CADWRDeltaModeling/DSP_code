#!/bin/env bash
extract_simulation_day()
{
   # Extract the simulation day from the filename
    # The filename is of the form prefix_salinity_100.nc
    # The simulation day is 100
    fname=$1
    # Remove the directory part of the filename
    fname=$(basename $fname)
    # Remove the prefix and suffix, leaving only the number
    fname=${fname#*_}
    fname=${fname%.*}
    echo $fname
}

add_days_to_start_date()
{
    # Add days to the start date
    # The start date is of the form 2005-01-24
    # The number of days to add is an integer
    start_date=$1
    days=$2
    days=$((days-1))
    new_date=$(date -d "$start_date + $days days" +%Y-%m-%d)
    echo $new_date
}

# Function ---------------------------------------------
get_start_date()
{
    param="$(readlink -f $1)"
    start_year=$(cat $param | grep 'start_year = ' | grep -Eo '[0-9]*')
    start_month=$(cat $param | grep 'start_month = ' | grep -Eo '[0-9]*')
    start_day=$(cat $param | grep 'start_day = ' | grep -Eo '[0-9]*')

    echo "${start_year}-${start_month}-${start_day}"
}

# Function ------------------------------------------
process_x2()
{
    # file_num is the first arg to this script
    # This script assumes it is the outputs directory where the files are located.
    file_num=$1
    date_to_process=$2
    station_bp=$3 # the station.bp filename
    model_start_date=$4

    echo "Processing X2 for file number $file_num for date $date_to_process on path $station_bp"
    # run for the file_num
    ulimit -s unlimited
    ln -sf ../$station_bp.bp station.bp
    ln -sf ../vgrid.in.3d vgrid.in
    ls -thral *.bp
    read_output10_xyz <<EOF
1
1
salinity
1
1
$file_num $file_num
1
EOF
    python $BAY_DELTA_SCHISM_HOME/bdschism/bdschism/x2_time_series.py --salt_data_file fort.18 --start $date_to_process --x2route station.bp --output x2_$file_num.csv --model_start $model_start_date
    # we expect 1 line of output per file and we want to append to x2.out
    # echo "${station_bp}_$file_num.out"
    tail -1 x2_$file_num.csv >> "${station_bp}_$file_num.out"
    # cleanup
    # rm fort.18 x2_$file_num.csv fort.20
}

# Function ---------------------------------------------
get_start_date()
{
    param="$(readlink -f $1)"
    start_year=$(cat $param | grep 'start_year = ' | grep -Eo '[0-9]*')
    start_month=$(cat $param | grep 'start_month = ' | grep -Eo '[0-9]*')
    start_day=$(cat $param | grep 'start_day = ' | grep -Eo '[0-9]*')

    echo "${start_year}-${start_month}-${start_day}"
}

file_num=$(basename "$1" | sed -E 's/[^0-9]*([0-9]+).*/\1/') # integer corresponding to salinity_##.nc file
simulation_start_date=`get_start_date ../param.nml` # of the form 2005-01-24
echo "Simulation start date from param.nml is $simulation_start_date"
date_to_process=`add_days_to_start_date $simulation_start_date $file_num`
echo "Model date to be processed is $date_to_process"

echo "Processing Bay-SJR X2 route............................................"
process_x2 "$file_num" "$date_to_process" x2_bay_sjr "$simulation_start_date"

echo "Processing Bay-NY-SJR X2 route............................................"
process_x2 "$file_num" "$date_to_process" x2_bay_nysjr "$simulation_start_date"

echo "Processing Bay-Suisun X2 route............................................"
process_x2 "$file_num" "$date_to_process" x2_bay_mzm "$simulation_start_date"

echo "Processing Bay-Sacramento X2 route............................................"
process_x2 "$file_num" "$date_to_process" x2_bay_sac "$simulation_start_date"