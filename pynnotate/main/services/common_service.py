"""Shared filesystem, normalization, and reporting helpers."""

def create_directory_safely(directory_path, root=None):
	import os
	
	try:
		os.makedirs(directory_path, exist_ok=True)
		
		test_file = os.path.join(directory_path, '.write_test')
		try:
			with open(test_file, 'w') as f:
				f.write('test')
			os.remove(test_file)
			return True
		except PermissionError:
			report_message(f"Permission denied to write in directory: {directory_path}. Try running as administrator or choose a different folder.", "error", "Permission Error", root)
			return False
		except Exception as e:
			report_message(f"Cannot write to directory {directory_path}: {e}", "error", "Directory Error", root)
			return False
			
	except PermissionError:
		report_message(f"Permission denied to create directory: {directory_path}. Try running as administrator or choose a different folder.", "error", "Permission Error", root)
		return False
	except FileExistsError:
		return True
	except Exception as e:
		report_message(f"Error creating directory {directory_path}: {e}", "error", "Directory Error", root)
		return False

def load_synonyms_from_str(input_str, root=None):
	import yaml

	try:
		syn_dict = yaml.safe_load(input_str)
		if not isinstance(syn_dict, dict):
			report_message("Parsed synonyms must be a dictionary.", "error", "Error", root)
			return {}
		return syn_dict
	except Exception as e:
		report_message(f"Failed to parse synonyms: {e}", "error", "Error", root)
		return {}

def combine_synonym_inputs(pasted_input, interactive_synonyms=None):
	import yaml

	try:
		pasted_synonyms = yaml.safe_load(pasted_input) if pasted_input.strip() else {}
	except yaml.YAMLError as e:
		raise ValueError(f"Could not parse the pasted synonyms: {e}") from e

	if pasted_synonyms is None:
		pasted_synonyms = {}
	if not isinstance(pasted_synonyms, dict):
		raise ValueError("Pasted synonyms must be a mapping of gene names to synonyms.")

	combined = {}
	for source in (pasted_synonyms, interactive_synonyms or {}):
		if not isinstance(source, dict):
			raise ValueError("Interactive synonyms must be a mapping of gene names to synonyms.")
		for gene, aliases in source.items():
			if not isinstance(gene, str) or not gene.strip():
				raise ValueError("Each synonym entry must have a non-empty gene name.")
			if isinstance(aliases, str):
				aliases = [aliases]
			if not isinstance(aliases, list) or any(not isinstance(alias, str) for alias in aliases):
				raise ValueError(f"Synonyms for '{gene}' must be text values.")

			gene = gene.strip()
			clean_aliases = [alias.strip() for alias in aliases if alias.strip()]
			if not clean_aliases:
				raise ValueError(f"Add at least one synonym for '{gene}'.")
			combined[gene] = list(dict.fromkeys(combined.get(gene, []) + clean_aliases))

	return combined

def merge_synonyms(base_dict, user_dict):
	merged = base_dict.copy()
	for key, synonyms in user_dict.items():
		if isinstance(synonyms, str):
			synonyms = [synonyms]
		elif not isinstance(synonyms, list):
			synonyms = list(synonyms) if synonyms else []
		
		if key in merged:
			merged[key] = list(dict.fromkeys(merged[key] + synonyms))
		else:
			merged[key] = synonyms
	return merged

def normalize(text):
	import unicodedata
	return unicodedata.normalize("NFKC", text).strip().upper()

def standardize_organism(name):

	import re
	return re.sub(r'\s+', ' ', (name or '').strip())

def report_message(msg, level="info", title=None, root=None):

	import logging

	title = title or level.capitalize()
	if root is not None:
		try:
			import tkinter.messagebox as messagebox

			def show_dialog():
				if level == "error":
					messagebox.showerror(title, msg, parent=root)
				elif level == "warning":
					messagebox.showwarning(title, msg, parent=root)
				else:
					messagebox.showinfo(title, msg, parent=root)

			root.after(0, show_dialog)
			return
		except Exception:
			pass 
	
	if level == "error":
		logging.error(f"{title}: {msg}")
	elif level == "warning":
		logging.warning(f"{title}: {msg}")
	else:
		logging.info(f"{title}: {msg}")

def sanitize_filename(filename):

	import re
	import platform
	
	if not filename:
		return "unnamed"
	
	invalid_chars = r'[<>:"|?*\\\/]'
	filename = re.sub(invalid_chars, '_', filename)
	
	if platform.system() == 'Windows':
		reserved = {'CON', 'PRN', 'AUX', 'NUL', 'COM1', 'COM2', 'COM3', 
				   'COM4', 'COM5', 'COM6', 'COM7', 'COM8', 'COM9',
				   'LPT1', 'LPT2', 'LPT3', 'LPT4', 'LPT5', 'LPT6', 
				   'LPT7', 'LPT8', 'LPT9'}
		
		name_only = filename.split('.')[0].upper()
		if name_only in reserved:
			filename = f"_{filename}"
	
	if len(filename) > 200:
		name, ext = filename.rsplit('.', 1) if '.' in filename else (filename, '')
		filename = name[:200-len(ext)-1] + ('.' + ext if ext else '')
	
	return filename.strip()
