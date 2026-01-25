using StaticArrays
using GeometryBasics
using BioStructures
using LinearAlgebra

"""
Ball types used in the coarse-grained representation.

Backbone balls are `NH_`, `CA_`, and `CO_`; the rest describe sidechain
functional groups.
"""

"""Convenience alias for 3D points used in this file."""
const Point3 = Point{3,Float64}

@enum BallTypes::UInt8 begin
    NH_; CA_; CO_; # Backbone balls
    MTL; #  4 -CH₃ ; in ALA, THR, ILE
    AL1; #  5 -CH₂- ; in ARG, ASN, ASP, CYS, LEU, PHE, SER, HIS, TRP, TYR, THR
    AL2; #  6 -CH₂-CH₂- ; in ARG, GLU, GLN, LYS, MET
    ISO; #  7 -CH(CH₃)₂ ; in ILE, VAL, LEU
    CN3; #  8 -N-C(NH₂)₂⁺ ; in ARG
    IMI; #  9 imidazole ring ; in HIS
    AMO; # 10 -NH₂ ; in LYS
    ACD; # 11 -COO⁻ ; in ASP, GLU
    AMD; # 12 -CONH₂ ; in ASN, GLN
    SH_; # 13 -SH ; in CYS
    SC_; # 14 -S-CH₃ ; in MET
    PHL; # 15 phenyl ring ; in PHE, TYR, TRP
    PYR; # 16 pyrrole ring ; in TRP
    OH_; # 17 -OH ; in SER, THR, TYR
    PRL; # 18 pyrrolidine ring ; in PRO
end

"""
Human-readable descriptions for each ball type.
"""
const BALL_INFO = Dict(
    NH_ => "NH_BB",
    CA_ => "Cα",
    CO_ => "C=O_BB",
    MTL => "-CH₃",
    AL1 => "-CH₂-",
    AL2 => "-CH₂-CH₂-",
    ISO => "-CH(CH₃)₂",
    CN3 => "-N-C(NH₂)₂⁺",
    IMI => "imidazole",
    AMO => "-NH₂",
    ACD => "-COO⁻",
    AMD => "-CONH₂",
    SH_ => "-SH",
    SC_ => "-S-CH₃",
    PHL => "phenyl",
    PYR => "pyrrole",
    OH_ => "-OH",
    PRL => "pyrrolidine"
)

"""
Short labels for each ball type (useful for output or debugging).
"""
const BALL_NAMES = Dict(
    NH_ => "NHB",
    CA_ => "CA",
    CO_ => "COB",
    MTL => "MTL",
    AL1 => "AL1",
    AL2 => "AL2",
    ISO => "ISO",
    CN3 => "CN3",
    IMI => "IMI",
    AMO => "AMO",
    ACD => "ACD",
    AMD => "AMD",
    SH_ => "SH",
    SC_ => "SC",
    PHL => "PHL",
    PYR => "PYR",
    OH_ => "OH",
    PRL => "PRL" 
)

"""
Sidechain atom definitions per residue (PDB atom names).

Each entry is a list of atom-name lists. Each inner list defines the atoms
whose centroid will be used as a ball position.
"""
const BALL_DEFS = Dict(
    "ALA" => [["CB"]],  # one atom sidechain
    "ARG" => [["CB"],["CG","CD"],["NE","CZ","NH1","NH2"]],
    "ASP" => [["CB"],["CG","OD1","OD2"]],
    "ASN" => [["CB"],["CG","OD1","ND2"]],
    "CYS" => [["CB"],["SG"]],
    "GLN" => [["CB","CG"],["CD","OE1","NE2"]],
    "GLU" => [["CB","CG"],["CD","OE1","OE2"]],
    "GLY" => [],
    "HIS" => [["CB"],["CG","ND1","CD2","CE1","NE2"]],
    "HYP" => [["CB","CG","CD"]],
    "ILE" => [["CB","CG1","CG2"],["CD1"]],
    "LEU" => [["CB"],["CG","CD1","CD2"]],
    "LYS" => [["CB","CG"],["CD","CE"],["NZ"]],
    "MET" => [["CB","CG"],["SD","CE"]],
    "PHE" => [["CB"],["CG","CD1","CD2","CE1","CE2","CZ"]],
    "PRO" => [["N","CA","CB","CG","CD"]],
    "SER" => [["CB"],["OG"]],
    "THR" => [["CB","CG2"],["OG1"]],
    "TRP" => [["CB"],["CG","CD1","NE1","CE2","CD2"],["CD2","CE2","CE3","CZ2","CH2","CZ3"]],
    "TYR" => [["CB"],["CG","CD1","CD2","CE1","CE2","CZ"],["OH"]],
    "VAL" => [["CB","CG1","CG2"]],
)

"""Atom types (PDB-like naming)."""
@enum AtomTypes::UInt8 begin
    CA; C; N; O
    CB
    CG; SG; OG1; CG2; OG; CG1
    CD; OD1; ND2; AD1; AD2; CD1; CD2; SD; OD2; ND1
    NE; OE1; OE2; CE; CE1; CE2; NE2; AE1; AE2; NE1
    CE3
    CZ; NZ; CZ2; CZ3
    NH1; NH2; CH2; OH
    OXT
    CH3
    ZZ
end

"""Residue types (3-letter codes)."""
@enum ResidueTypes::UInt8 begin
    GLY; ARG; HIS; LYS; ASP; GLU; ASN; CYS; GLN; SER
    THR; TYR; ALA; ILE; LEU; MET; PHE; TRP; VAL; PRO
    HYP; ACE; ZZZ
end

"""
Sidechain ball types per residue in the order expected by `BALL_DEFS`.
"""
const SIDECHAIN_DEFS = Dict{String, Vector{BallTypes}}(
    "GLY" => [],
    "ALA" => [MTL],
    "ARG" => [AL1, AL2, CN3],
    "ASN" => [AL1, AMD],
    "ASP" => [AL1, ACD],
    "CYS" => [AL1, SH_],
    "GLN" => [AL2, AMD],
    "GLU" => [AL2, ACD],
    "HIS" => [AL1, IMI],
    "ILE" => [ISO, AL1],
    "LEU" => [AL1, ISO],
    "LYS" => [AL2, AL2, AMD],
    "MET" => [AL2, SC_],
    "PHE" => [AL1, PHL],
    "PRO" => [PRL],
    "SER" => [AL1, OH_],
    "THR" => [AL2, OH_],
    "TRP" => [AL1, PYR, PHL],
    "TYR" => [AL1, PHL, OH_],
    "VAL" => [ISO],
)

const STANDARD_AA = Set([
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL"
])

# q: generate a function that for a given list of residue.atoms returns a vector with:
# atom.coords if the atom is BioStructures.Atom type
# or atom['A'].coords if the atom is a BioStructures.DisorderedAtom type
function get_atom_coords(atom)
    if atom isa BioStructures.Atom
        return atom.coords
    elseif atom isa BioStructures.DisorderedAtom
    # take the first alternative
        #println("Disordered atom $atom.number $(atom.name), taking first alternative.")
        println(atom)
        return atom['A'].coords
    else
        @warn "Unknown atom type: $(typeof(atom))"
    end
end

"""
ResidueModel

Stores a residue name/number and a dictionary of ball coordinates.
The dictionary includes backbone balls (`NH_`, `CA_`, `CO_`) and any
sidechain balls defined by `BALL_DEFS`/`SIDECHAIN_DEFS`.
"""
struct ResidueModel 
    res_name::String
    res_number::Int
    # Dictionary of ball coordinates
    balls::Dict{BallTypes,Point3}
    res_list::Vector{BallTypes}
    # inner constructor, genrating a ResidueModel from BioStructures residue
    function ResidueModel(res::BioStructures.Residue)
        balls = Dict{BallTypes,Point3}()
        # Validate residue name
        if !haskey(SIDECHAIN_DEFS, res.name)
            @warn "Unknown residue name: $(res.name)"
        end

        # Validate backbone atoms (N, CA, C)
        for atom_name in ("N", "CA", "C")
            if !haskey(res.atoms, atom_name)
                @warn "Residue $(res.name) is missing backbone atom: $atom_name"
            end
        end

        # Backbone balls (N, CA, C)
        balls[NH_] = get_atom_coords(res.atoms["N"])
        balls[CA_] = get_atom_coords(res.atoms["CA"])
        balls[CO_] = get_atom_coords(res.atoms["C"])
        residue_model_balls = SIDECHAIN_DEFS[res.name]

        # Calculate sidechain ball positions
        res_type = res.name
        # println("Processing residue: $res_type at position $(res.number)")
        if haskey(BALL_DEFS, res_type)
            ball_defs = BALL_DEFS[res_type]  # a list of lists of atom names
            for (i, ball_def) in enumerate(ball_defs) # number of sidechain balls
                atom_coords = [get_atom_coords(res.atoms[atom_name])
                               for atom_name in ball_def
                               if haskey(res.atoms, atom_name)]
                if !isempty(atom_coords)
                    # Compute centroid of the atoms for ball position
                    centroid = sum(atom_coords) / length(atom_coords)
                    balls[residue_model_balls[i]] = centroid
                end
            end
        else
            error("No BALL_DEFS entry for residue: $res_type")
        end

        new(res.name, res.number, balls, SIDECHAIN_DEFS[res_type])
    end      
end


struct ProteinChainModel
    chain_id::String
    residues::Vector{ResidueModel}

    function ProteinChainModel(chain::BioStructures.Chain)
        residue_models = ResidueModel[]
        # use only standard residues
        for res in values(chain.residues)
            if !(res.name in STANDARD_AA)
                @warn "Skipping non-standard residue: $(res.name) at position $(res.number)"
                continue
            end
            push!(residue_models, ResidueModel(res))
        end
        # sort residues by residue number
        sort!(residue_models, by = r -> r.res_number)
        new(String(chain.id), residue_models)
    end
end

# Function to access residue models in a ProteinChainModel by residue number
function get_residue_model(protein::ProteinChainModel, res_number::Int)
    for res_model in protein.residues
        if res_model.res_number == res_number
            return res_model
        end
    end
    @warn "Residue number $res_number not found in chain $(protein.chain_id)"
    return nothing
end

# Print residue model information in a readable format
# keep float number formatting with 3 decimal places
function Base.show(io::IO, res_model::ResidueModel)
    println(io, "Residue: $(res_model.res_name) $(res_model.res_number)")
    for (ball_type, coord) in res_model.balls
        ball_name = BALL_NAMES[ball_type]
        println(io, "  Ball: $ball_name at $(round.(coord, digits=3))")
    end
end

# calculate CA distance between two residues in a ProteinChainModel
function ca_distance(protein::ProteinChainModel, res_num1::Int, res_num2::Int)
    res_model1 = get_residue_model(protein, res_num1)
    res_model2 = get_residue_model(protein, res_num2)
    if res_model1 === nothing || res_model2 === nothing
        error("One or both residues not found in chain $(protein.chain_id)")
    end
    ca1 = res_model1.balls[CA_]
    ca2 = res_model2.balls[CA_]
    # calculate Euclidean distance of two GeometryBasics.Point3f objects
    return norm(ca1 - ca2)
end

# calculate the closest distance between any two balls of two residues
# add an option to return the ball types involved in the minimum distance
function min_ball_distance(protein::ProteinChainModel, res_num1::Int, res_num2::Int; return_types::Bool=false)
    res_model1 = get_residue_model(protein, res_num1)
    res_model2 = get_residue_model(protein, res_num2)
    if res_model1 === nothing || res_model2 === nothing
        error("One or both residues not found in chain $(protein.chain_id)")
    end
    pairs1 = collect(res_model1.balls)
    pairs2 = collect(res_model2.balls)
    min_d2 = Inf
    min_types = (NH_, NH_)
    @inbounds for (type1, coord1) in pairs1
        for (type2, coord2) in pairs2
            d2 = sum(abs2, coord1 - coord2)
            if d2 < min_d2
                min_d2 = d2
                min_types = (type1, type2)
                if min_d2 == 0.0
                    return return_types ? (0.0, min_types...) : 0.0
                end
            end
        end
    end
    dist = sqrt(min_d2)
    return return_types ? (dist, min_types...) : dist
end

# struc = downloadpdb("1CRN")
struc = retrievepdb("1CRN")
chain_A = struc["A"]
protein_model = ProteinChainModel(chain_A);


