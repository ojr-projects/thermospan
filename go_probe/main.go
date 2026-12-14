package main

import (
	"fmt"
	"os"
)

func main() {
	if len(os.Args) < 2 {
		fmt.Fprintf(os.Stderr, "usage: go_probe <run-v005|donor-map-umi|donor-count-screen> ...\n")
		os.Exit(1)
	}
	switch os.Args[1] {
	case "run-v005":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe run-v005 <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runV005Ablation(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "run-v01":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe run-v01 <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runV01Upgrades(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "export-m0":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe export-m0 <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runExportM0(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "run-v02":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe run-v02 <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runV02Pipeline(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "shadow-vault":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe shadow-vault <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runShadowVault(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "check-threads":
		if len(os.Args) != 5 {
			fmt.Fprintf(os.Stderr, "usage: go_probe check-threads <ws_dir> <proc_dir> <out_json>\n")
			os.Exit(1)
		}
		if err := runCheckThreads(os.Args[2], os.Args[3], os.Args[4]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "run-m5":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe run-m5 <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runM5Repair(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "export-v03-models":
		if len(os.Args) != 4 {
			fmt.Fprintf(os.Stderr, "usage: go_probe export-v03-models <ws_dir> <proc_dir>\n")
			os.Exit(1)
		}
		if err := runExportV03ModelsAndLobo(os.Args[2], os.Args[3]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "donor-map-umi":
		if len(os.Args) != 6 {
			fmt.Fprintf(os.Stderr, "usage: go_probe donor-map-umi <donor_5c_tsv> <r1_gz> <r2_gz> <out_map_tsv>\n")
			os.Exit(1)
		}
		if err := runDonorMapUMI(os.Args[2], os.Args[3], os.Args[4], os.Args[5]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	case "donor-count-screen":
		if len(os.Args) != 9 {
			fmt.Fprintf(os.Stderr, "usage: go_probe donor-count-screen <umi_map_tsv> <ctrl1_r1> <ctrl2_r1> <rec1_r1> <rec2_r1> <donor_splits_tsv> <out_tsv>\n")
			os.Exit(1)
		}
		if err := runDonorCountScreen(os.Args[2], os.Args[3:7], os.Args[7], os.Args[8]); err != nil {
			fmt.Fprintf(os.Stderr, "ERROR: %v\n", err)
			os.Exit(1)
		}
	default:
		fmt.Fprintf(os.Stderr, "unknown command: %s\n", os.Args[1])
		os.Exit(1)
	}
}
