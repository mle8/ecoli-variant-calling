HOME_DIR="/rsrch3/home/infec_dis/Shelburne_Lab/projects/Shropshire_projects/EcVC"
PROJECT_DIR="$HOME_DIR/basecalled_runs/EcVC_MinION_Run2_07172025_MinhLe"

# -------- Aggregate NanoStats into one wide TSV --------
SUMMARY_TSV="/rsrch8/home/hlth_prof/mle8/Thesis_Project/NanoPlot_summary_MinION_2.tsv"
echo -e "sample\tmean_read_length\tmedian_read_length\tread_length_N50\tsd_read_length\ttotal_bases\tmean_read_quality\tnum_reads\tpct_above_q15" > "$SUMMARY_TSV"

# Each OUTDIR should contain NanoStats.txt
find "$PROJECT_DIR" -maxdepth 2 -type f -name "*NanoStats.txt" | sort | while read -r stats; do
    sample="$(basename "$(dirname "$stats")")"

    mean_len=""
    median_len=""
    n50=""
    sd_len=""
    total_bases=""
    mean_qual=""
    num_reads=""
    pct_q15=""

    while IFS= read -r line; do
        case "$line" in
            "Mean read length:"*)
                mean_len=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            "Median read length:"*)
                median_len=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            "Read length N50:"*)
                n50=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            "STDEV read length:"*)
                sd_len=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            "Total bases:"*)
                total_bases=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            "Mean read quality:"*)
                mean_qual=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            "Number of reads:"*)
                num_reads=$(echo "$line" | awk -F':' '{print $2}' | xargs | tr -d ',')
                ;;
            ">Q15:"*)
                # Example: ">Q15:  26241 (100.0%) 391.4Mb"
                pct_q15=$(echo "$line" | awk -F'[()]' '{print $2}' | sed 's/%//')
                ;;
        esac
    done < "$stats"

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
        "$sample" "$mean_len" "$median_len" "$n50" "$sd_len" "$total_bases" "$mean_qual" "$num_reads" "$pct_q15" \
        >> "$SUMMARY_TSV"
done

echo "✅ NanoPlot summary saved to: $SUMMARY_TSV"