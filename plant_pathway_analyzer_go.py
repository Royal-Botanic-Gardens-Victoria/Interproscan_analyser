#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict, Counter
import json
import sys
from pathlib import Path
import re
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
from matplotlib import cm
import seaborn as sns
import pandas as pd
import requests
import time
from multiprocessing import Pool, cpu_count, Manager
import functools
from tqdm import tqdm
import configparser
import os
import gzip
import pickle

#v2.71
# T. R. Allnutt 2025; with GLM 4.6


# Set style for better-looking plots
plt.style.use('seaborn-v0_8')
sns.set_palette("husl")

class PlantPathwayAnalyzerGO:
	def __init__(self, tsv_file=None, output_dir=None, num_processes=None, db_path=None):
		self.tsv_file = tsv_file
		self.output_dir = output_dir
		self.num_processes = num_processes if num_processes else cpu_count()
		self.pathway_counts = defaultdict(int)
		self.gene_pathway_map = defaultdict(set)
		self.pathway_gene_map = defaultdict(set)
		
		# Set output directory (default: current directory)
		if self.output_dir:
			self.output_path = Path(self.output_dir)
		else:
			self.output_path = Path.cwd()
		
		# Set output root name from input filename
		if self.tsv_file:
			input_path = Path(self.tsv_file)
			self.output_root = input_path.stem
		else:
			self.output_root = "plant_pathway_analysis"
		
		# Create output directory
		self.output_path.mkdir(exist_ok=True)
		
		# Database path configuration
		if db_path:
			self.db_path = Path(db_path)
		else:
			self.db_path = Path.cwd() / "go_database"
		
		self.db_path.mkdir(exist_ok=True)
		
		# Color palette for plots
		self.color_palette = sns.color_palette("husl", 20).as_hex()
		
		# GO term information cache
		self.go_term_info = {}
		
		# Database files
		self.go_basic_file = self.db_path / "go-basic.obo"
		self.go_info_file = self.db_path / "go_info.pkl"
		self.config_file = self.db_path / "config.ini"
		
		# Plant-specific GO term categorization
		self.go_category_rules = {
			# Metabolism - Primary
			'glycolysis': {
				'go_terms': ['GO:0006096', 'GO:0006099', 'GO:0019318', 'GO:0019319'],
				'keywords': ['glycolysis', 'embden-meyerhof', 'glucose degradation', 'glucose catabolism']
			},
			'gluconeogenesis': {
				'go_terms': ['GO:0006094'],
				'keywords': ['gluconeogenesis', 'glucose synthesis']
			},
			'pentose phosphate': {
				'go_terms': ['GO:0006098', 'GO:0019325', 'GO:0019326'],
				'keywords': ['pentose phosphate', 'pentose phosphate pathway', 'ppp']
			},
			'tca cycle': {
				'go_terms': ['GO:0006099', 'GO:0006101'],
				'keywords': ['tca cycle', 'citric acid cycle', 'krebs cycle', 'tricarboxylic acid cycle']
			},
			'respiration': {
				'go_terms': ['GO:0045333', 'GO:0022900', 'GO:0022904'],
				'keywords': ['respiration', 'oxidative phosphorylation', 'cellular respiration', 'electron transport chain']
			},
			'fatty acid synthesis': {
				'go_terms': ['GO:0006633', 'GO:0019395'],
				'keywords': ['fatty acid synthesis', 'fatty acid biosynthesis', 'lipid synthesis']
			},
			'fatty acid degradation': {
				'go_terms': ['GO:0006635', 'GO:0006631'],
				'keywords': ['fatty acid degradation', 'fatty acid beta-oxidation', 'beta-oxidation']
			},
			'amino acid synthesis': {
				'go_terms': ['GO:0008652', 'GO:0008640'],
				'keywords': ['amino acid synthesis', 'amino acid biosynthesis']
			},
			'amino acid degradation': {
				'go_terms': ['GO:0006520', 'GO:0006569'],
				'keywords': ['amino acid degradation', 'amino acid catabolism']
			},
			'nitrogen assimilation': {
				'go_terms': ['GO:0006807', 'GO:0044271'],
				'keywords': ['nitrogen assimilation', 'nitrogen fixation', 'nitrate reduction']
			},
			'starch metabolism': {
				'go_terms': ['GO:0005982', 'GO:0005983'],
				'keywords': ['starch biosynthesis', 'starch degradation', 'starch metabolism']
			},
			'sucrose metabolism': {
				'go_terms': ['GO:0005985', 'GO:0005984'],
				'keywords': ['sucrose biosynthesis', 'sucrose degradation', 'sucrose metabolism']
			},
			'photosynthesis': {
				'go_terms': ['GO:0015979', 'GO:0019684', 'GO:0019685'],
				'keywords': ['photosynthesis', 'light reaction', 'dark reaction', 'calvin cycle', 'chlorophyll']
			},
			
			# Metabolism - Secondary
			'phenylpropanoid': {
				'go_terms': ['GO:0009698', 'GO:0009699', 'GO:0009700', 'GO:0009701', 'GO:0009702', 'GO:0009703'],
				'keywords': ['phenylpropanoid', 'lignin', 'flavonoid', 'anthocyanin']
			},
			'terpenoid': {
				'go_terms': ['GO:0016101', 'GO:0016102', 'GO:0016103', 'GO:0016104'],
				'keywords': ['terpenoid', 'monoterpene', 'sesquiterpene', 'diterpene', 'carotenoid', 'isoprenoid']
			},
			'alkaloid': {
				'go_terms': ['GO:0009833', 'GO:0009834'],
				'keywords': ['alkaloid']
			},
			'glucosinolate': {
				'go_terms': ['GO:0019137', 'GO:0019138'],
				'keywords': ['glucosinolate']
			},
			
			# Plant Hormones
			'auxin': {
				'go_terms': ['GO:0009851', 'GO:0009850', 'GO:0009852'],
				'keywords': ['auxin', 'iaa', 'indole-3-acetate', 'indole-3-acetic acid']
			},
			'cytokinin': {
				'go_terms': ['GO:0009735', 'GO:0009736'],
				'keywords': ['cytokinin', 'zeatin', 'kinetin']
			},
			'gibberellin': {
				'go_terms': ['GO:0009686', 'GO:0009687', 'GO:0009688'],
				'keywords': ['gibberellin', 'ga', 'gibberellic acid']
			},
			'abscisic acid': {
				'go_terms': ['GO:0009737', 'GO:0009738'],
				'keywords': ['abscisic acid', 'aba']
			},
			'ethylene': {
				'go_terms': ['GO:0009697', 'GO:0009696'],
				'keywords': ['ethylene']
			},
			'brassinosteroid': {
				'go_terms': ['GO:0009740', 'GO:0009741'],
				'keywords': ['brassinosteroid', 'br', 'brassinolide']
			},
			'jasmonate': {
				'go_terms': ['GO:0009753', 'GO:0009751'],
				'keywords': ['jasmonate', 'ja', 'jasmonic acid']
			},
			'salicylic acid': {
				'go_terms': ['GO:0009751', 'GO:0009752'],
				'keywords': ['salicylic acid', 'sa']
			},
			
			# Stress Response
			'pathogen defense': {
				'go_terms': ['GO:0006952', 'GO:0009620', 'GO:0009626', 'GO:0009814', 'GO:0009815'],
				'keywords': ['pathogen', 'defense', 'hypersensitive', 'hr', 'sir', 'sar', 'immune response']
			},
			'abiotic stress': {
				'go_terms': ['GO:0009408', 'GO:0009414', 'GO:0009415', 'GO:0009409', 'GO:0006979', 'GO:0006970'],
				'keywords': ['drought', 'salt', 'heat', 'cold', 'oxidative', 'ros', 'osmotic stress']
			},
			
			# Development
			'cell cycle': {
				'go_terms': ['GO:0007049', 'GO:0000278', 'GO:0000279'],
				'keywords': ['cell cycle', 'cell division', 'dna replication', 'mitosis']
			},
			'organ development': {
				'go_terms': ['GO:0048436', 'GO:0048437', 'GO:0048440', 'GO:0048439'],
				'keywords': ['leaf', 'root', 'flower', 'seed', 'embryogenesis', 'organ development']
			},
			'reproduction': {
				'go_terms': ['GO:0009506', 'GO:0009507', 'GO:0009566', 'GO:0009568'],
				'keywords': ['pollination', 'fertilization', 'reproduction', 'gametophyte', 'sporophyte']
			},
			
			# Transport
			'membrane transport': {
				'go_terms': ['GO:0022857', 'GO:0022858', 'GO:0022859'],
				'keywords': ['transport', 'abc transporter', 'ion transport', 'sugar transport', 'membrane transport']
			},
			'vesicular transport': {
				'go_terms': ['GO:0016192', 'GO:0006897', 'GO:0006898'],
				'keywords': ['secretory', 'endocytosis', 'vesicle', 'golgi', 'exocytosis']
			},
			
			# Transcription Regulation
			'transcription factors': {
				'go_terms': ['GO:0003700', 'GO:0003677', 'GO:0006355'],
				'keywords': ['transcription factor', 'myb', 'bzip', 'nfy', 'nf-y', 'transcription regulation']
			},
			'epigenetics': {
				'go_terms': ['GO:0006338', 'GO:0006337', 'GO:0006325'],
				'keywords': ['methylation', 'histone', 'chromatin', 'epigenetic']
			},
			
			# Protein Processing
			'protein synthesis': {
				'go_terms': ['GO:0006412', 'GO:0003735', 'GO:0006414'],
				'keywords': ['translation', 'ribosome', 'protein synthesis']
			},
			'protein degradation': {
				'go_terms': ['GO:0006511', 'GO:0016570', 'GO:0006505'],
				'keywords': ['ubiquitin', 'proteasome', 'autophagy', 'protein degradation', 'protein catabolism']
			},
			
			# Signal Transduction
			'protein kinases': {
				'go_terms': ['GO:0004672', 'GO:0004674', 'GO:0005524'],
				'keywords': ['kinase', 'phosphorylation', 'protein kinase']
			},
			'signal transduction': {
				'go_terms': ['GO:0007165', 'GO:0007166', 'GO:0007167'],
				'keywords': ['signal transduction', 'signaling', 'signal']
			},
			
			# Membrane and Transport
			'membrane proteins': {
				'go_terms': ['GO:0016020', 'GO:0016021', 'GO:0016022'],
				'keywords': ['membrane', 'integral membrane', 'membrane protein']
			},
			'transporters': {
				'go_terms': ['GO:0005215', 'GO:0022857', 'GO:0005216'],
				'keywords': ['transporter', 'channel', 'carrier']
			},
			
			# DNA/RNA processing
			'dna binding': {
				'go_terms': ['GO:0003677', 'GO:0003700'],
				'keywords': ['dna binding', 'transcription factor', 'dna']
			},
			'rna binding': {
				'go_terms': ['GO:0003723', 'GO:0003729'],
				'keywords': ['rna binding', 'rna', 'ribonucleic acid']
			},
			'nucleic acid binding': {
				'go_terms': ['GO:0003676'],
				'keywords': ['nucleic acid binding', 'nucleic acid']
			},
			
			# Enzyme activities
			'hydrolases': {
				'go_terms': ['GO:0016787', 'GO:0016798', 'GO:0016793'],
				'keywords': ['hydrolase', 'hydrolysis']
			},
			'oxidoreductases': {
				'go_terms': ['GO:0016491', 'GO:0016492'],
				'keywords': ['oxidoreductase', 'oxidation', 'reduction']
			},
			'transferases': {
				'go_terms': ['GO:0016740', 'GO:0016741'],
				'keywords': ['transferase', 'transfer']
			},
			'lyases': {
				'go_terms': ['GO:0016829', 'GO:0016830'],
				'keywords': ['lyase', 'cleavage']
			},
			'isomerases': {
				'go_terms': ['GO:0016853', 'GO:0016854'],
				'keywords': ['isomerase', 'isomerization']
			},
			'ligases': {
				'go_terms': ['GO:0016874', 'GO:0016875'],
				'keywords': ['ligase', 'ligation']
			},
		}
	
	def setup_database(self):
		"""Download and setup GO database for offline use."""
		print("Setting up GO database for offline use...")
		print(f"Database will be stored in: {self.db_path}")
		
		# Create database directory
		self.db_path.mkdir(exist_ok=True)
		
		# Download GO basic ontology file
		print("\nDownloading GO Basic Ontology...")
		go_url = "http://purl.obolibrary.org/obo/go/go-basic.obo"
		
		try:
			response = requests.get(go_url, stream=True, timeout=30)
			response.raise_for_status()
			
			total_size = int(response.headers.get('content-length', 0))
			downloaded = 0
			
			with open(self.go_basic_file, 'wb') as f:
				for chunk in response.iter_content(chunk_size=8192):
					if chunk:
						f.write(chunk)
						downloaded += len(chunk)
						if total_size > 0:
							percent = (downloaded / total_size) * 100
							print(f"\r  Progress: {percent:.1f}%", end='', flush=True)
			
			print(f"\n✓ GO Basic Ontology downloaded to {self.go_basic_file}")
			
		except Exception as e:
			print(f"✗ Error downloading GO Basic Ontology: {e}")
			return False
		
		# Parse and save GO information
		print("\nParsing GO terms...")
		self.parse_go_obo()
		
		# Save configuration
		config = configparser.ConfigParser()
		config['Database'] = {
			'version': time.strftime('%Y-%m-%d'),
			'source': 'http://purl.obolibrary.org/obo/go/go-basic.obo',
			'total_terms': str(len(self.go_term_info))
		}
		
		with open(self.config_file, 'w') as f:
			config.write(f)
		
		print(f"✓ Configuration saved to {self.config_file}")
		print(f"✓ Database setup complete! {len(self.go_term_info)} GO terms parsed")
		print("\nYou can now run the analysis offline using:")
		print(f"  python plant_pathway_analyzer_go.py -i your_file.tsv -db {self.db_path}")
		
		return True
	
	def parse_go_obo(self):
		"""Parse GO OBO file and extract term information."""
		print(f"  Parsing {self.go_basic_file}...")
		
		self.go_term_info = {}
		current_term = {}
		
		with open(self.go_basic_file, 'r') as f:
			for line in f:
				line = line.strip()
				
				if line == '[Term]':
					# Save previous term if exists
					if current_term and 'id' in current_term:
						go_id = current_term['id']
						self.go_term_info[go_id] = {
							'name': current_term.get('name', ''),
							'definition': current_term.get('def', ''),
							'is_obsolete': current_term.get('is_obsolete', 'false') == 'true'
						}
					current_term = {}
				elif line.startswith('id: GO:'):
					current_term['id'] = line.split(': ')[1].strip()
				elif line.startswith('name: '):
					current_term['name'] = line.split(': ', 1)[1].strip()
				elif line.startswith('def: '):
					# Extract definition from quotes
					def_match = re.search(r'"([^"]*)"', line)
					if def_match:
						current_term['def'] = def_match.group(1)
				elif line.startswith('is_obsolete: '):
					current_term['is_obsolete'] = line.split(': ')[1].strip()
				elif line == '' and current_term:
					# End of term
					if 'id' in current_term:
						go_id = current_term['id']
						self.go_term_info[go_id] = {
							'name': current_term.get('name', ''),
							'definition': current_term.get('def', ''),
							'is_obsolete': current_term.get('is_obsolete', 'false') == 'true'
						}
					current_term = {}
		
		# Save parsed info to pickle for faster loading
		with open(self.go_info_file, 'wb') as f:
			pickle.dump(self.go_term_info, f)
		
		print(f"  Parsed {len(self.go_term_info)} GO terms")
	
	def load_database(self):
		"""Load GO database from local files."""
		if not self.go_info_file.exists():
			if self.go_basic_file.exists():
				print(f"Found GO OBO file, parsing...")
				self.parse_go_obo()
			else:
				print(f"GO database not found at {self.db_path}")
				print("Please run setup first:")
				print(f"  python plant_pathway_analyzer_go.py -setup -db {self.db_path}")
				return False
		else:
			print(f"Loading GO database from {self.go_info_file}...")
			with open(self.go_info_file, 'rb') as f:
				self.go_term_info = pickle.load(f)
			print(f"Loaded {len(self.go_term_info)} GO terms")
		
		return True
	
	def fetch_go_term_info(self, go_id):
		"""Fetch GO term information from local database or cache."""
		if go_id in self.go_term_info:
			return self.go_term_info[go_id]
		
		# If not found in local database, try to fetch from API (fallback)
		try:
			url = f"https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/{go_id}"
			headers = {"Accept": "application/json"}
			
			response = requests.get(url, headers=headers, timeout=10)
			if response.status_code == 200:
				data = response.json()
				if 'results' in data and data['results']:
					term_info = data['results'][0]
					self.go_term_info[go_id] = {
						'name': term_info.get('name', ''),
						'definition': term_info.get('definition', {}).get('text', '') if isinstance(term_info.get('definition', {}), dict) else str(term_info.get('definition', '')),
						'ancestors': term_info.get('ancestors', [])
					}
					return self.go_term_info[go_id]
		except Exception:
			pass
		
		# Fallback - store basic info
		self.go_term_info[go_id] = {
			'name': go_id,
			'definition': '',
			'is_obsolete': False
		}
		return self.go_term_info[go_id]
	
	def categorize_go_terms(self, go_terms):
		"""Categorize GO terms into plant pathways."""
		categories = set()
		
		for go_id in go_terms:
			# Direct GO term matching
			for pathway_group, pathway_info in self.go_category_rules.items():
				if go_id in pathway_info['go_terms']:
					categories.add(pathway_group)
			
			# Fetch GO term info for keyword matching
			if go_id.startswith('GO:'):
				go_info = self.fetch_go_term_info(go_id)
				
				# Skip obsolete terms
				if go_info.get('is_obsolete', False):
					continue
				
				go_name = go_info['name'].lower() if isinstance(go_info['name'], str) else str(go_info['name']).lower()
				go_def = go_info['definition'].lower() if isinstance(go_info['definition'], str) else str(go_info['definition']).lower()
				
				# Keyword matching
				for pathway_group, pathway_info in self.go_category_rules.items():
					for keyword in pathway_info['keywords']:
						if keyword in go_name or keyword in go_def:
							categories.add(pathway_group)
			else:
				# This might be a description, do keyword matching directly
				go_desc = go_id.lower()
				for pathway_group, pathway_info in self.go_category_rules.items():
					for keyword in pathway_info['keywords']:
						if keyword in go_desc:
							categories.add(pathway_group)
		
		return categories
	
	def get_category_hierarchy(self, pathway_group):
		"""Get the hierarchical category for a pathway group."""
		hierarchy_map = {
			# Primary Metabolism
			'glycolysis': ('Metabolism', 'Primary Metabolism'),
			'gluconeogenesis': ('Metabolism', 'Primary Metabolism'),
			'pentose phosphate': ('Metabolism', 'Primary Metabolism'),
			'tca cycle': ('Metabolism', 'Primary Metabolism'),
			'respiration': ('Metabolism', 'Primary Metabolism'),
			'fatty acid synthesis': ('Metabolism', 'Primary Metabolism'),
			'fatty acid degradation': ('Metabolism', 'Primary Metabolism'),
			'amino acid synthesis': ('Metabolism', 'Primary Metabolism'),
			'amino acid degradation': ('Metabolism', 'Primary Metabolism'),
			'nitrogen assimilation': ('Metabolism', 'Primary Metabolism'),
			'starch metabolism': ('Metabolism', 'Primary Metabolism'),
			'sucrose metabolism': ('Metabolism', 'Primary Metabolism'),
			'photosynthesis': ('Metabolism', 'Primary Metabolism'),
			
			# Secondary Metabolism
			'phenylpropanoid': ('Metabolism', 'Secondary Metabolism'),
			'terpenoid': ('Metabolism', 'Secondary Metabolism'),
			'alkaloid': ('Metabolism', 'Secondary Metabolism'),
			'glucosinolate': ('Metabolism', 'Secondary Metabolism'),
			
			# Plant Hormones
			'auxin': ('Plant Hormone Pathways', 'Auxin'),
			'cytokinin': ('Plant Hormone Pathways', 'Cytokinin'),
			'gibberellin': ('Plant Hormone Pathways', 'Gibberellin'),
			'abscisic acid': ('Plant Hormone Pathways', 'Abscisic Acid'),
			'ethylene': ('Plant Hormone Pathways', 'Ethylene'),
			'brassinosteroid': ('Plant Hormone Pathways', 'Brassinosteroid'),
			'jasmonate': ('Plant Hormone Pathways', 'Jasmonate'),
			'salicylic acid': ('Plant Hormone Pathways', 'Salicylic Acid'),
			
			# Stress Response
			'pathogen defense': ('Stress Response', 'Biotic Stress'),
			'abiotic stress': ('Stress Response', 'Abiotic Stress'),
			
			# Development
			'cell cycle': ('Development', 'Cell Division'),
			'organ development': ('Development', 'Organ Development'),
			'reproduction': ('Development', 'Reproduction'),
			
			# Transport
			'membrane transport': ('Transport', 'Membrane Transport'),
			'vesicular transport': ('Transport', 'Vesicular Transport'),
			'membrane proteins': ('Transport', 'Membrane Proteins'),
			'transporters': ('Transport', 'Transporters'),
			
			# Transcription Regulation
			'transcription factors': ('Transcription Regulation', 'Transcription Factors'),
			'epigenetics': ('Transcription Regulation', 'Epigenetics'),
			'dna binding': ('Transcription Regulation', 'DNA Binding'),
			'rna binding': ('Transcription Regulation', 'RNA Binding'),
			'nucleic acid binding': ('Transcription Regulation', 'Nucleic Acid Binding'),
			
			# Protein Processing
			'protein synthesis': ('Protein Processing', 'Protein Synthesis'),
			'protein degradation': ('Protein Processing', 'Protein Degradation'),
			
			# Signal Transduction
			'protein kinases': ('Signal Transduction', 'Protein Kinases'),
			'signal transduction': ('Signal Transduction', 'Signal Transduction'),
			
			# Enzyme Activities
			'hydrolases': ('Enzyme Activities', 'Hydrolases'),
			'oxidoreductases': ('Enzyme Activities', 'Oxidoreductases'),
			'transferases': ('Enzyme Activities', 'Transferases'),
			'lyases': ('Enzyme Activities', 'Lyases'),
			'isomerases': ('Enzyme Activities', 'Isomerases'),
			'ligases': ('Enzyme Activities', 'Ligases'),
		}
		
		return hierarchy_map.get(pathway_group, ('Other', 'Uncategorized'))
	
	def parse_interpro_tsv(self):
		"""Parse InterProScan TSV file and extract GO terms from column 13."""
		if not self.tsv_file:
			print("Error: No input file specified")
			return False
			
		print(f"Parsing InterProScan results from {self.tsv_file}...")
		
		try:
			with open(self.tsv_file, 'r') as f:
				reader = csv.reader(f, delimiter='\t')
				
				# Read first few lines to debug
				print("\nDebug: First 5 lines of input file:")
				for i, row in enumerate(reader):
					if i >= 5:
						break
					print(f"  Line {i+1}: {len(row)} columns")
					if len(row) > 0:
						print(f"	First column: {row[0]}")
					if len(row) > 13:
						print(f"	Column 13 (GO): {row[13]}")
				
				# Reset file pointer
				f.seek(0)
				reader = csv.reader(f, delimiter='\t')
				
				for row_num, row in enumerate(reader, start=1):
					# Skip header lines if present
					if row and row[0].startswith('#'):
						continue
					
					if len(row) < 14:  # Need at least 14 columns for GO data
						if row_num <= 10:  # Only print first 10 warnings
							print(f"Warning: Line {row_num} has only {len(row)} columns, skipping...")
						continue
					
					gene_id = row[0]  # First column is protein ID
					interpro_id = row[11] if len(row) > 11 else ""  # InterPro ID is in column 11
					go_column = row[13] if len(row) > 13 else ""  # GO terms are in column 13
					
					if go_column and go_column != '-':
						# Handle multiple GO terms (separated by |)
						go_terms = [go.strip() for go in go_column.split('|') if go.strip()]
						
						for go_term in go_terms:
							if go_term.startswith('GO:'):
								self.pathway_counts[go_term] += 1
								self.gene_pathway_map[gene_id].add(go_term)
								self.pathway_gene_map[go_term].add(gene_id)
		
		except FileNotFoundError:
			print(f"Error: File {self.tsv_file} not found!")
			return False
		except Exception as e:
			print(f"Error parsing TSV file: {e}")
			return False
		
		print(f"Parsed {len(self.gene_pathway_map)} genes with GO annotations")
		print(f"Found {len(self.pathway_counts)} unique GO terms")
		
		# Debug: Print first few GO terms found
		if self.pathway_counts:
			print("\nFirst 20 GO terms found:")
			for i, (go_term, count) in enumerate(sorted(self.pathway_counts.items(), key=lambda x: x[1], reverse=True)):
				if i >= 20:
					break
				print(f"  {go_term}: {count} genes")
		else:
			print("\nNo GO terms found in the input file!")
			print("Please check that:")
			print("1. The file has at least 14 columns")
			print("2. Column 13 (index 13) contains GO term IDs")
			print("3. GO IDs are in format like 'GO:0003677'")
			return False
		
		return True
	
	def process_go_term_batch(self, go_term_batch):
		"""Process a batch of GO terms in parallel."""
		results = []
		
		for go_term in go_term_batch:
			categories = self.categorize_go_terms([go_term])
			
			if categories:
				for pathway_group in categories:
					category, subcategory = self.get_category_hierarchy(pathway_group)
					results.append({
						'go_term': go_term,
						'category': category,
						'subcategory': subcategory,
						'pathway_group': pathway_group,
						'gene_count': self.pathway_counts[go_term],
						'genes': list(self.pathway_gene_map[go_term])
					})
			else:
				# No category matched
				results.append({
					'go_term': go_term,
					'category': 'Other',
					'subcategory': 'Uncategorized',
					'pathway_group': 'Uncategorized',
					'gene_count': self.pathway_counts[go_term],
					'genes': list(self.pathway_gene_map[go_term])
				})
		
		return results
	
	def map_to_plant_hierarchy_parallel(self):
		"""Map GO terms to plant-specific hierarchy using multiprocessing."""
		print(f"Mapping GO terms to plant-specific hierarchy using {self.num_processes} processes...")
		
		# Get all unique GO terms
		all_go_terms = list(self.pathway_counts.keys())
		print(f"Processing {len(all_go_terms)} unique GO terms...")
		
		# Split GO terms into batches for parallel processing
		batch_size = max(1, len(all_go_terms) // self.num_processes)
		go_term_batches = [all_go_terms[i:i + batch_size] for i in range(0, len(all_go_terms), batch_size)]
		
		# Process batches in parallel
		start_time = time.time()
		
		with Pool(processes=self.num_processes) as pool:
			# Use tqdm for progress bar
			results = []
			with tqdm(total=len(go_term_batches), desc="Processing GO terms") as pbar:
				for batch_results in pool.imap_unordered(self.process_go_term_batch, go_term_batches):
					results.extend(batch_results)
					pbar.update(1)
		
		end_time = time.time()
		print(f"Parallel processing completed in {end_time - start_time:.2f} seconds")
		
		# Aggregate results
		hierarchy_counts = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
		hierarchy_gene_map = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
		
		mapped_count = 0
		unmapped_count = 0
		
		for result in results:
			go_term = result['go_term']
			category = result['category']
			subcategory = result['subcategory']
			pathway_group = result['pathway_group']
			gene_count = result['gene_count']
			genes = result['genes']
			
			hierarchy_counts[category][subcategory][pathway_group] += gene_count
			hierarchy_gene_map[category][subcategory][pathway_group].update(genes)
			
			if category == 'Other' and subcategory == 'Uncategorized':
				unmapped_count += 1
			else:
				mapped_count += 1
		
		print(f"Mapped {mapped_count} GO terms to plant hierarchy")
		print(f"Unmapped GO terms: {unmapped_count}")
		
		# Print unmapped GO terms for debugging (limited)
		if unmapped_count > 0:
			print("\nUnmapped GO terms (first 20):")
			unmapped_terms = []
			for result in results:
				if result['category'] == 'Other' and result['subcategory'] == 'Uncategorized':
					unmapped_terms.append(result['go_term'])
					if len(unmapped_terms) >= 20:
						break
			for go_term in unmapped_terms:
				print(f"  {go_term}: {self.pathway_counts[go_term]} genes")
		
		return hierarchy_counts, hierarchy_gene_map
	
	def create_pie_chart(self, data, title, filename, threshold=0.02):
		"""Create a pie chart with the given data."""
		if not data:
			print(f"Warning: No data to create chart {title}")
			return
		
		# Filter small slices and combine them as "Other"
		filtered_data = {}
		other_count = 0
		
		for label, count in data.items():
			percentage = count / sum(data.values())
			if percentage < threshold:
				other_count += count
			else:
				filtered_data[label] = count
		
		if other_count > 0:
			filtered_data['Other'] = other_count
		
		# Create figure
		fig, ax = plt.subplots(figsize=(10, 8))
		
		# Prepare data
		labels = list(filtered_data.keys())
		sizes = list(filtered_data.values())
		colors = self.color_palette[:len(labels)]
		
		# Create pie chart
		wedges, texts, autotexts = ax.pie(sizes, labels=None, colors=colors, autopct='%1.1f%%',
										  startangle=90, textprops={'fontsize': 10})
		
		# Customize the chart
		ax.set_title(title, fontsize=14, fontweight='bold', pad=20)
		
		# Create legend with counts
		legend_labels = [f'{label}: {count} genes' for label, count in zip(labels, sizes)]
		ax.legend(wedges, legend_labels, title="Categories", loc="center left", bbox_to_anchor=(1, 0, 0.5, 1))
		
		# Adjust layout
		plt.tight_layout()
		
		# Save figure
		plt.savefig(filename, dpi=300, bbox_inches='tight')
		plt.close()
		
		print(f"Created pie chart: {filename}")
	
	def create_hierarchical_tables_and_charts(self, hierarchy_counts, hierarchy_gene_map):
		"""Create hierarchical tables and pie charts at levels 1-3."""
		print("\n" + "="*80)
		print("HIERARCHICAL PATHWAY ANALYSIS")
		print("="*80)
		
		# Initialize data structures for all levels
		level1_data = {}
		level2_data = {}
		level3_data = {}
		
		# Collect data for each level
		for category, subcategories in hierarchy_counts.items():
			level1_genes = set()
			level1_count = 0
			
			for subcategory, pathways in subcategories.items():
				level2_genes = set()
				level2_count = 0
				
				for pathway_group, count in pathways.items():
					level3_genes = hierarchy_gene_map[category][subcategory][pathway_group]
					level3_data[f"{category} > {subcategory} > {pathway_group}"] = len(level3_genes)
					
					level2_genes.update(level3_genes)
					level2_count += count
				
				level2_data[f"{category} > {subcategory}"] = len(level2_genes)
				level1_genes.update(level2_genes)
				level1_count += level2_count
			
			level1_data[category] = len(level1_genes)
		
		# Create Level 1 pie chart and table
		if level1_data:
			level1_chart = self.output_path / f"{self.output_root}_level1_pie.png"
			level1_table = self.output_path / f"{self.output_root}_level1_table.tsv"
			
			print(f"\nLEVEL 1 - Major Biological Categories:")
			print("-" * 50)
			
			# Create table
			with open(level1_table, 'w', newline='') as f:
				writer = csv.writer(f, delimiter='\t')
				writer.writerow(['Category', 'Gene_Count', 'Percentage'])
				
				total_genes = sum(level1_data.values())
				for category, gene_count in sorted(level1_data.items(), key=lambda x: x[1], reverse=True):
					percentage = (gene_count / total_genes) * 100
					print(f"  {category}: {gene_count} genes ({percentage:.1f}%)")
					writer.writerow([category, gene_count, f"{percentage:.2f}%"])
			
			# Create pie chart
			self.create_pie_chart(level1_data, "Level 1: Major Biological Categories", str(level1_chart))
			print(f"  Level 1 table saved: {level1_table}")
			print(f"  Level 1 chart saved: {level1_chart}")
		
		# Create Level 2 pie chart and table
		if level2_data:
			level2_chart = self.output_path / f"{self.output_root}_level2_pie.png"
			level2_table = self.output_path / f"{self.output_root}_level2_table.tsv"
			
			print(f"\nLEVEL 2 - Subcategories:")
			print("-" * 50)
			
			# Create table
			with open(level2_table, 'w', newline='') as f:
				writer = csv.writer(f, delimiter='\t')
				writer.writerow(['Category', 'Subcategory', 'Gene_Count', 'Percentage'])
				
				total_genes = sum(level2_data.values())
				for full_path, gene_count in sorted(level2_data.items(), key=lambda x: x[1], reverse=True):
					parts = full_path.split(' > ')
					category = parts[0]
					subcategory = parts[1]
					percentage = (gene_count / total_genes) * 100
					print(f"  {category} > {subcategory}: {gene_count} genes ({percentage:.1f}%)")
					writer.writerow([category, subcategory, gene_count, f"{percentage:.2f}%"])
			
			# Create pie chart
			self.create_pie_chart(level2_data, "Level 2: Pathway Subcategories", str(level2_chart))
			print(f"  Level 2 table saved: {level2_table}")
			print(f"  Level 2 chart saved: {level2_chart}")
		
		# Create Level 3 pie chart and table
		if level3_data:
			level3_chart = self.output_path / f"{self.output_root}_level3_pie.png"
			level3_table = self.output_path / f"{self.output_root}_level3_table.tsv"
			
			print(f"\nLEVEL 3 - Specific Pathways:")
			print("-" * 50)
			
			# Create table
			with open(level3_table, 'w', newline='') as f:
				writer = csv.writer(f, delimiter='\t')
				writer.writerow(['Category', 'Subcategory', 'Pathway', 'Gene_Count', 'Percentage'])
				
				total_genes = sum(level3_data.values())
				for full_path, gene_count in sorted(level3_data.items(), key=lambda x: x[1], reverse=True):
					parts = full_path.split(' > ')
					category = parts[0]
					subcategory = parts[1]
					pathway = parts[2]
					percentage = (gene_count / total_genes) * 100
					print(f"  {category} > {subcategory} > {pathway}: {gene_count} genes ({percentage:.1f}%)")
					writer.writerow([category, subcategory, pathway, gene_count, f"{percentage:.2f}%"])
			
			# Create pie chart
			self.create_pie_chart(level3_data, "Level 3: Specific Pathways", str(level3_chart))
			print(f"  Level 3 table saved: {level3_table}")
			print(f"  Level 3 chart saved: {level3_chart}")
		
		return {
			'level1': level1_data,
			'level2': level2_data,
			'level3': level3_data
		}
	
	def generate_statistics(self):
		"""Generate pathway statistics."""
		print("\n" + "="*60)
		print("PATHWAY ANALYSIS SUMMARY")
		print("="*60)
		
		# Total statistics
		total_genes = len(self.gene_pathway_map)
		total_go_terms = len(self.pathway_counts)
		genes_with_go = len([g for g in self.gene_pathway_map if self.gene_pathway_map[g]])
		
		print(f"Total genes analyzed: {total_genes}")
		print(f"Genes with GO annotations: {genes_with_go}")
		print(f"Total unique GO terms found: {total_go_terms}")
		
		# Avoid division by zero
		if total_genes > 0:
			print(f"GO coverage: {(genes_with_go/total_genes)*100:.1f}%")
		else:
			print("GO coverage: 0.0% (no genes analyzed)")
		
		return {
			'total_genes': total_genes,
			'genes_with_go': genes_with_go,
			'total_go_terms': total_go_terms
		}
	
	def write_results(self, hierarchical_data):
		"""Write results to output files using the input filename as root."""
		# Write detailed pathway summary
		summary_file = self.output_path / f"{self.output_root}_detailed_summary.tsv"
		print(f"\nWriting detailed pathway summary to {summary_file}...")
		
		with open(summary_file, 'w', newline='') as f:
			writer = csv.writer(f, delimiter='\t')
			writer.writerow(['GO_Term', 'Gene_Assignments', 'Category', 'Subcategory', 'Pathway_Group', 'Genes'])
			
			for go_term, count in sorted(self.pathway_counts.items(), key=lambda x: x[1], reverse=True):
				# Get mapping info if available
				categories = self.categorize_go_terms([go_term])
				if categories:
					# Use first category for display
					pathway_group = list(categories)[0]
					category, subcategory = self.get_category_hierarchy(pathway_group)
				else:
					category = 'Other'
					subcategory = 'Uncategorized'
					pathway_group = 'Uncategorized'
				
				genes = sorted(list(self.pathway_gene_map[go_term]))
				writer.writerow([go_term, count, category, subcategory, pathway_group, ';'.join(genes)])
		
		# Write gene-centric view
		gene_file = self.output_path / f"{self.output_root}_genes.tsv"
		print(f"Writing gene-centric view to {gene_file}...")
		
		with open(gene_file, 'w', newline='') as f:
			writer = csv.writer(f, delimiter='\t')
			writer.writerow(['Gene_ID', 'GO_Count', 'Categories', 'GO_Terms'])
			
			for gene_id in sorted(self.gene_pathway_map.keys()):
				go_terms = sorted(list(self.gene_pathway_map[gene_id]))
				categories = set()
				
				# Get categories for this gene
				for go_term in go_terms:
					gene_categories = self.categorize_go_terms([go_term])
					for pathway_group in gene_categories:
						category, subcategory = self.get_category_hierarchy(pathway_group)
						categories.add(f"{category}/{subcategory}")
				
				if not categories:
					categories.add("Other/Uncategorized")
				
				writer.writerow([gene_id, len(go_terms), ';'.join(sorted(categories)), ';'.join(go_terms)])
		'''
		# Write JSON report
		json_file = self.output_path / f"{self.output_root}_report.json"
		print(f"Writing JSON report to {json_file}...")
		
		report = {
			'summary': self.generate_statistics(),
			'hierarchical_data': hierarchical_data,
			'go_counts': dict(self.pathway_counts),
			'gene_go_map': {k: list(v) for k, v in self.gene_pathway_map.items()},
			'go_gene_map': {k: list(v) for k, v in self.pathway_gene_map.items()},
			'go_term_info': self.go_term_info
		}
		
		with open(json_file, 'w') as f:
			json.dump(report, f, indent=2)
		'''
		
		print(f"\nResults written to directory: {self.output_path}")
		print(f"  - Detailed Summary: {summary_file}")
		print(f"  - Genes: {gene_file}")
		#print(f"  - Report: {json_file}")
		print(f"  - Hierarchical tables and charts: {self.output_path}/")
	
	def run_analysis(self):
		"""Run the complete pathway analysis."""
		print("Starting Plant Pathway Analysis with Direct GO Term Parsing (Multiprocessing)...")
		print(f"Using {self.num_processes} CPU cores for parallel processing")
		
		# Load database first
		if not self.load_database():
			return None, None
		
		# Parse the TSV file
		if not self.parse_interpro_tsv():
			return None, None
		
		# Check if we found any GO terms
		if not self.pathway_counts:
			print("\nERROR: No GO terms found in the input file!")
			print("Please check your input file format.")
			return None, None
		
		# Map to plant hierarchy using multiprocessing
		hierarchy_counts, hierarchy_gene_map = self.map_to_plant_hierarchy_parallel()
		
		# Create hierarchical tables and charts
		hierarchical_data = self.create_hierarchical_tables_and_charts(hierarchy_counts, hierarchy_gene_map)
		
		# Generate statistics
		stats = self.generate_statistics()
		
		# Write results
		self.write_results(hierarchical_data)
		
		print("\nAnalysis complete!")
		return stats, hierarchical_data


def main():
	parser = argparse.ArgumentParser(
		description="Analyze InterProScan results for plant genomes using direct GO term parsing and hierarchical visualization with multiprocessing",
		formatter_class=argparse.RawDescriptionHelpFormatter,
		epilog="""
Examples:
  # Setup database for offline use
  python plant_pathway_analyzer_go.py -setup
  
  # Setup database in custom location
  python plant_pathway_analyzer_go.py -setup -db /path/to/go_database
  
  # Run analysis with default output directory
  python plant_pathway_analyzer_go.py -i plant_interpro.tsv
  
  # Run analysis with custom output directory
  python plant_pathway_analyzer_go.py -i plant_interpro.tsv -o /path/to/output_dir
  
  # Run analysis with custom database location
  python plant_pathway_analyzer_go.py -i plant_interpro.tsv -db /path/to/go_database -o /path/to/output_dir
  
  # Run analysis with specific number of processes
  python plant_pathway_analyzer_go.py -i plant_interpro.tsv -o /path/to/output_dir -p 8
		"""
	)
	
	parser.add_argument('-i', '--input',
						help='Input InterProScan TSV file from plant genome with GO terms in column 13')
	parser.add_argument('-o', '--output',
						help='Output directory (default: current directory)')
	parser.add_argument('-p', '--processes', type=int,
						help=f'Number of processes to use (default: all available cores)')
	parser.add_argument('-db', '--database', 
						help='Path to GO database directory (default: ./go_database)')
	parser.add_argument('-setup', action='store_true',
						help='Download and setup GO database for offline use')
	
	args = parser.parse_args()
	
	# Check required packages
	try:
		import matplotlib.pyplot as plt
		import seaborn as sns
		from tqdm import tqdm
	except ImportError as e:
		print(f"Error: Required package not found. Please install with:")
		print(f"pip install matplotlib seaborn tqdm requests")
		sys.exit(1)
	
	# Handle setup mode
	if args.setup:
		analyzer = PlantPathwayAnalyzerGO(db_path=args.database)
		success = analyzer.setup_database()
		sys.exit(0 if success else 1)
	
	# Check for required input file
	if not args.input:
		print("Error: Input file required. Use -i to specify input file.")
		print("Use -setup to download GO database first.")
		sys.exit(1)
	
	# Create analyzer and run
	analyzer = PlantPathwayAnalyzerGO(args.input, args.output, args.processes, args.database)
	stats, hierarchical_data = analyzer.run_analysis()
	
	if stats is None:
		sys.exit(1)


if __name__ == "__main__":
	main()