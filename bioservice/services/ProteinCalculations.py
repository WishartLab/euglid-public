from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint as IP

def calculateWeight(sequence):
  """
  Calculate the molecular weight of a protein sequence.
  
  Args:
    sequence (str): The protein sequence as a string of amino acid letters
      
  Returns:
    float: The molecular weight in Daltons
  """
  residue = {
    "A": 71.08,   "C": 103.14,  "D": 115.09,  "E": 129.12,
    "F": 147.18,  "G": 57.06,   "H": 137.15,  "I": 113.17,
    "K": 128.18,  "L": 113.17,  "M": 131.21,  "N": 114.11,
    "P": 97.12,   "Q": 128.14,  "R": 156.2,   "S": 87.08,
    "T": 101.11,  "V": 99.14,   "W": 186.21,  "Y": 163.18
  }
  
  weight = 0
  
  for amino_acid in sequence:
    if amino_acid in residue:
      weight += residue[amino_acid]
  
  # Add water molecule weight (H2O = 18.01)
  result = weight + 18.01
  return result


def calculateIsoelectricPoint(sequence):
  """
  Calculate the isoelectric point of a protein sequence using BioPython.
  
  Args:
    sequence (str): The protein sequence
      
  Returns:
    float: The estimated isoelectric point
  """
  protein_analysis = IP(sequence)
  return round(protein_analysis.pi(), 4)



def getCysMet(sequence):
  """
  Calculate the percentage of cysteine and methionine residues in a sequence.
  
  Args:
    sequence (str): The protein sequence
      
  Returns:
    tuple: (cys_ratio, met_ratio, cys_met_ratio) as formatted strings with %
  """
  if len(sequence) == 0:
    return "null", "null", "null"
  
  cys_count = sequence.upper().count('C')
  met_count = sequence.upper().count('M')
  seq_len = len(sequence)
  
  cys_ratio = f"{(cys_count / seq_len * 100):.2f}%"
  met_ratio = f"{(met_count / seq_len * 100):.2f}%"
  cys_met_ratio = f"{((cys_count + met_count) / seq_len * 100):.2f}%"
  
  return cys_ratio, met_ratio, cys_met_ratio


def getTryptophanTyrosine(sequence):
  """
  Calculate the percentage of tryptophan and tyrosine residues in a sequence.
  
  Args:
    sequence (str): The protein sequence
      
  Returns:
    tuple: (tryp_ratio, tyr_ratio, tryp_tyr_ratio) as formatted strings with %
  """
  if len(sequence) == 0:
    return "null", "null", "null"
  
  tryp_count = sequence.upper().count('W')  # Tryptophan
  tyr_count = sequence.upper().count('Y')   # Tyrosine
  seq_len = len(sequence)
  
  tryp_ratio = f"{(tryp_count / seq_len * 100):.2f}%"
  tyr_ratio = f"{(tyr_count / seq_len * 100):.2f}%"
  tryp_tyr_ratio = f"{((tryp_count + tyr_count) / seq_len * 100):.2f}%"
  
  return tryp_ratio, tyr_ratio, tryp_tyr_ratio


def getGCContent(sequence):
  """
  Calculate the GC content of a DNA/RNA sequence.
  
  Args:
    sequence (str): The DNA/RNA sequence
      
  Returns:
    str: GC content as a formatted percentage string
  """
  if len(sequence) == 0:
    return "0.00%"
  
  gc_count = sequence.upper().count('G') + sequence.upper().count('C')
  gc_content = (gc_count / len(sequence)) * 100
  
  return f"{gc_content:.2f}%"


def getGCskew(sequence):
  """
  Calculate the GC skew of a DNA sequence.
  GC skew = (G - C) / (G + C)
  
  Args:
    sequence (str): The DNA sequence
      
  Returns:
    str: GC skew as a formatted decimal string
  """
  g_count = sequence.upper().count('G')
  c_count = sequence.upper().count('C')
  
  if (g_count + c_count) == 0:
    return "0.00"
  
  gc_skew = (g_count - c_count) / (g_count + c_count)
  return f"{gc_skew:.2f}"


def getUVAbsorbance(sequence, molecular_weight):
  """
  Calculate UV absorbance at 280nm for a protein sequence.
  Uses extinction coefficients for W, Y, and C residues.
  
  Args:
    sequence (str): The protein sequence
    molecular_weight (float): The molecular weight in Daltons
      
  Returns:
    str: UV absorbance (OD) as a formatted decimal string
  """
  w_count = sequence.upper().count('W')  # Tryptophan
  y_count = sequence.upper().count('Y')  # Tyrosine  
  c_count = sequence.upper().count('C')  # Cysteine
  
  # Extinction coefficients at 280nm (M^-1 cm^-1)
  # Assume 1 mg/ml concentration
  od = (5690 * w_count + 1280 * y_count + 120 * c_count) / molecular_weight
  
  return f"{od:.4f}"