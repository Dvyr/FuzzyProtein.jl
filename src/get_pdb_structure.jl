using BioStructures

# Downloads and parses PDB entry 1FLT (adenylate kinase)
struc = retrievepdb("1E9G")

# Or force mmCIF format (recommended for newer/large entries)
struc = retrievepdb("1E9G"; format=MMCIFFormat)

# Example: count chains and residues
println("Chains: ", countchains(struc))
println("Residues: ", countresidues(struc, standardselector))  # excludes heteroatoms/water

# Get residue for a given atom
atom = struc["A"][1]["CA"]
println("Residue for atom CA in chain A residue 1: ", atom.residue)

# All Cα atoms in chain A, residue 1–50
ca_atoms = collectatoms(struc, sel"name CA and chain A and resnumber <= 50")
println("Cα atoms in chain A, residues 1-50: ", length(ca_atoms))
# Print the atoms with their residue name and number
for atom in ca_atoms
    res = atom.residue
    println("Residue: ", res.name, " ", res.number, " Atom: ", atom.name)
end