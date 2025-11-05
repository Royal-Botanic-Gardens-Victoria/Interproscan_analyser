# Interproscan analyser
T.R. Allnutt 2025, written with GLM 4.6

Summarises pathways from Interproscan tsv results using GO terms for plant genomes.

First run interproscan with GO terms in tsv output, e.g.
```
  interproscan.sh --disable-precalc -goterms -appl PFAM -d ./ -i proteins.faa`
```

Analyze InterProScan results for plant genomes using direct GO terms


Options:
```
  -h, --help            show this help message and exit
  
  -i INPUT, --input INPUT
                        Input InterProScan TSV file from plant genome with GO terms in column 13
                        
  -o OUTPUT, --output OUTPUT
                        Output directory (default: current directory)
                        
  -p PROCESSES, --processes PROCESSES
                        Number of processes to use (default: all available cores)
                        
  -db DATABASE, --database DATABASE
                        Path to GO database directory (default: ./go_database)
                        
  -setup                Download and setup GO database for offline use
  ```

Examples:

  Setup database for offline use - run this first
  ```
    python plant_pathway_analyzer_go.py -setup
```
  Setup database in custom location
  ```
    python plant_pathway_analyzer_go.py -setup -db /path/to/go_database
```
  Run analysis with default output directory
  ```
    python plant_pathway_analyzer_go.py -i plant_interpro.tsv
```
  Run analysis with custom output directory
  ```
    python plant_pathway_analyzer_go.py -i plant_interpro.tsv -o /path/to/output_dir
```
  Run analysis with custom database location
  ```
    python plant_pathway_analyzer_go.py -i plant_interpro.tsv -db /path/to/go_database -o /path/to/output_dir
```
  Run analysis with specific number of processes
  ```
    python plant_pathway_analyzer_go.py -i plant_interpro.tsv -o /path/to/output_dir -p 8
```


