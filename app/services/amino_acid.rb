# One-letter to three-letter amino acid names.
#
# It exists because two sources this pipeline joins spell the same change two
# ways: ANNOVAR writes `p.N883H` and ClinVar's variant_summary writes
# `p.Asn883His`. Comparing them without normalising is how PS1 silently never
# matches — the join would run, return nothing, and look exactly like "no known
# pathogenic variant at this residue".
module AminoAcid
  THREE_LETTER = {
    "A" => "Ala", "R" => "Arg", "N" => "Asn", "D" => "Asp", "C" => "Cys",
    "Q" => "Gln", "E" => "Glu", "G" => "Gly", "H" => "His", "I" => "Ile",
    "L" => "Leu", "K" => "Lys", "M" => "Met", "F" => "Phe", "P" => "Pro",
    "S" => "Ser", "T" => "Thr", "W" => "Trp", "Y" => "Tyr", "V" => "Val",
    # Stop, in the spellings ANNOVAR and HGVS each use. Carried so a nonsense
    # change is recognised and then declined, rather than parsed as a missense to
    # some amino acid called "X".
    "X" => "Ter", "*" => "Ter", "U" => "Sec", "O" => "Pyl"
  }.freeze

  STOP = "Ter".freeze

  # Three-letter back to one, with a stop as "*" (HGVS's `Ter`, VEP's `*`).
  ONE_LETTER = THREE_LETTER.except("X").invert.freeze

  module_function

  # nil for anything that is not an amino acid.
  def one_letter(code)
    text = code.to_s.strip
    return nil if text.empty?
    return (THREE_LETTER.key?(text.upcase) ? text.upcase.sub("X", "*") : nil) if text.length == 1

    ONE_LETTER[text.capitalize]
  end

  # nil for anything that is not an amino acid, which the caller must treat as
  # "this is not a missense change" rather than as a lookup that failed.
  def three_letter(code)
    text = code.to_s.strip
    return nil if text.empty?
    return THREE_LETTER[text.upcase] if text.length == 1

    normalized = text.capitalize
    THREE_LETTER.value?(normalized) ? normalized : nil
  end

  def stop?(code) = three_letter(code) == STOP
end
