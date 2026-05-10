.PHONY: fast full validate zip clean

fast:
	Rscript run_fast.R

full:
	Rscript run_all.R

validate:
	Rscript tools/check_package.R

zip:
	Rscript tools/make_zip.R

clean:
	rm -rf simulation/results/quick real_data/results/quick real_data/data/processed/quick outputs/logs/*.log outputs/logs/package_validation.txt
