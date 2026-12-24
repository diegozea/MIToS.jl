# File Formats
# ============

abstract type AbstractSequenceFormat <: FileFormat end

abstract type MSAFormat <: AbstractSequenceFormat end

abstract type SequenceFormat <: AbstractSequenceFormat end

"""
    support_eachmsa(format::Type{<:MSAFormat}) -> Bool

Return whether `format` supports [`eachmsa`](@ref). The default is `false`.
To support a new format, define `MIToS.MSA.support_eachmsa(::Type{MyFormat}) = true` and
implement [`hasnextmsa`](@ref) and `parse_file(io, format, output; kwargs...)`.

When `support_eachmsa` returns `true`, [`read_file`](@ref) calls [`hasnextmsa`](@ref)
after reading the first alignment and warns the user to use `eachmsa` if another follows.
When `support_eachmsa` returns `false`, `read_file` calls `parse_file` directly.
"""
function support_eachmsa(::Type{<:MSAFormat})
    # Explicit returns keep these constant traits visible to Julia 1.13 coverage.
    return false
end

"""
Read an alignment line, using a byte delimiter for the buffered `readuntil` method.
Buffered inputs retain the newline so a line can be put back unchanged.
"""
_read_msa_line(io::IO) = readline(io)
_read_msa_line(io::TranscodingStream) = String(readuntil(io, 0x0a; keep = true))

"""
    hasnextmsa(io::TranscodingStream, format::Type; strict::Bool=false) -> Bool
    hasnextmsa(io::TranscodingStream, header::Regex; strict::Bool=false) -> Bool

Check for another alignment in a buffered input, leaving its beginning available to read.
The regular-expression method skips blank lines and checks the next line against `header`.
It returns `false` at the end of the input or for a different header. With `strict=true`,
an unexpected nonblank line raises an `ArgumentError` instead.

To support a new `MSAFormat` in [`eachmsa`](@ref), declare [`support_eachmsa`](@ref) as
`true` and define this method and `parse_file(io, format, output; kwargs...)` for the format.
`eachmsa` gives both methods the same buffered input and uses `strict=true`.
The parser must read one alignment at a time. If it reads a line belonging to the next
alignment, preserve its newline with
`readline(io; keep=true)` and put it back with `TranscodingStreams.unread(io, codeunits(line))`.
Neither method should close the input. A format with a header pattern can delegate to the
regular-expression method, forwarding `strict`.

`read_file` also uses this interface to warn when another alignment follows.
"""
function hasnextmsa(io::TranscodingStream, header::Regex; strict::Bool = false)
    while !eof(io)
        line = _read_msa_line(io)
        stripped = strip(line)
        isempty(stripped) && continue
        # Put the line back before checking the header so an error does not consume it.
        TranscodingStreams.unread(io, codeunits(line))
        found = occursin(header, stripped)
        strict && !found && throw(ArgumentError("Invalid alignment header: $stripped"))
        return found
    end
    false
end

# Mappings
# ========

# It checks sequence lengths
function _fill_aln_seq_ann!(aln, seq_ann::IOBuffer, seq::String, init::Int, nres::Int, i)
    if length(seq) != nres
        throw(
            ErrorException(
                string(
                    "There is an aligned sequence with different number of columns [ ",
                    length(seq),
                    " != ",
                    nres,
                    " ]:\n",
                    seq,
                ),
            ),
        )
    end
    j = 1
    @inbounds for res in seq
        aln[i, j] = res
        j > 1 && write(seq_ann, ',')
        if res != '-' && res != '.'
            write(seq_ann, string(init))
            init += 1
        end
        j += 1
    end
    String(take!(seq_ann)), init - 1
end

function _to_msa_mapping(sequences::Array{String,1})
    nseq = size(sequences, 1)
    nres = length(sequences[1])
    aln = Array{Residue}(undef, nseq, nres)
    mapp = Array{String}(undef, nseq)
    # sizehint should be enough to store the mappings for the titin (~35000 residues long)
    seq_ann = IOBuffer(; append = true, sizehint = 6 * nres)
    for i = 1:nseq
        # It checks sequence lengths
        mapp[i], last = _fill_aln_seq_ann!(aln, seq_ann, sequences[i], 1, nres, i)
    end
    msa = NamedArray(aln)
    # MSA constructors adds dimension names
    # setdimnames!(msa, ("Seq","Col"))
    (msa, mapp)
end

function _to_msa_mapping(sequences::Array{String,1}, ids)
    nseq = size(sequences, 1)
    nres = length(sequences[1])
    aln = Array{Residue}(undef, nseq, nres)
    mapp = Array{String}(undef, nseq)
    seq_ann = IOBuffer(; append = true, sizehint = 6 * nres)
    sep = r"/|-"
    for i = 1:nseq
        fields = split(ids[i], sep)
        init = length(fields) == 3 ? parse(Int, fields[2]) : 1
        mapp[i], last = _fill_aln_seq_ann!(aln, seq_ann, sequences[i], init, nres, i)
        if length(fields) == 3
            end_coordinate = parse(Int, fields[3])
            if last != end_coordinate
                throw(
                    ErrorException(
                        string(
                            "The last residue in sequence ",
                            i,
                            " (residue number ",
                            last,
                            ") doesn't match the sequence coordinate indicated on sequence name (",
                            end_coordinate,
                            ").",
                        ),
                    ),
                )
            end
        end
    end
    msa = NamedArray(
        aln,
        (
            OrderedDict{String,Int}(zip(ids, 1:nseq)),
            OrderedDict{String,Int}(string(i) => i for i = 1:nres),
        ),
        ("Seq", "Col"),
    )
    msa, mapp
end

# Check sequence length
# ---------------------
#
# Functions to be used in _pre_read... functions
# This checks that all the sequences have the same length,
# Use _convert_to_matrix_residues(SEQS, _get_msa_size(SEQS))
# instead of convert(Matrix{Residue},SEQS)
# if SEQS was generated by pre_read... calling _check_seq_...

function _check_seq_and_id_number(IDS, SEQS)
    if length(SEQS) != length(IDS)
        throw(
            ErrorException(
                "The number of sequences is different from the number of names.",
            ),
        )
    end
end

function _check_seq_len(IDS, SEQS)
    N = length(SEQS)
    _check_seq_and_id_number(IDS, SEQS)
    if N > 1
        first_length = length(SEQS[1])
        for i = 2:N
            len = length(SEQS[i])
            if len != first_length
                throw(
                    ErrorException(
                        "The sequence $(IDS[i]) has $len residues. " *
                        "$first_length residues are expected.",
                    ),
                )
            end
        end
    end
end


# Disambiguate Sequences
# ----------------------

"""
    OnlineSequenceNameDisambiguator

A state-holding object that can *disambiguate raw sequence identifiers
one-by-one* while you stream an MSA or sequence file.

It remembers every generated name (`new2old`), mapping each new name to
its original sequence name, and tracks the next suffix count for each
original name via `old2count`. This lets you both check for collisions
in O(1) and reconstruct the full original → new name mapping afterward.

# Fields

  - `new2old::Dict{String,String}` ― map *generated name → original sequence name*
  - `old2count::Dict{String,Int}` ― next suffix counter per original sequence name
"""
mutable struct OnlineSequenceNameDisambiguator
    new2old::OrderedDict{String,String}   # maps each issued name to its original sequence name
    old2count::Dict{String,Int}           # next “(n)” suffix to try for each original sequence name
end

function OnlineSequenceNameDisambiguator()
    OnlineSequenceNameDisambiguator(OrderedDict{String,String}(), Dict{String,Int}())
end

# build “base” or “base(n)” given a count
function _candidate_seqname(base_name, count::Int)
    count == 0 ? base_name : string(base_name, "(", count, ")")
end

"""
    _disambiguate_seqname!(disambiguator::OnlineSequenceNameDisambiguator, original_seqname; fail_on_duplicate_seqnames=false)

Given an `original_seqname` (as it appears in the input), return a **unique** identifier
and record the choice inside `disambiguator`.

The algorithm tries the bare name first, then appends monotonically increasing
suffixes `(1)`, `(2)`, ... until it finds one that hasn't been used yet.

Returns the collision-free identifier for use in your alignment or output.
With `fail_on_duplicate_seqnames = true`, throw `ArgumentError` on a repeated input name
before renaming it or emitting a warning.
"""
function _disambiguate_seqname!(
    disambiguator::OnlineSequenceNameDisambiguator,
    original_seqname;
    fail_on_duplicate_seqnames::Bool = false,
)
    if fail_on_duplicate_seqnames && haskey(disambiguator.old2count, original_seqname)
        throw(ArgumentError("Duplicate sequence identifier: $(repr(original_seqname))."))
    end
    # start with whatever counter we’ve already recorded (0 if first time)
    n = get!(disambiguator.old2count, original_seqname, 0)
    name = _candidate_seqname(original_seqname, n)

    # bump until we find an unused name
    while haskey(disambiguator.new2old, name)
        n += 1
        name = _candidate_seqname(original_seqname, n)
    end

    # record both the next counter *and* the generated name
    disambiguator.old2count[original_seqname] = n + 1
    disambiguator.new2old[name] = original_seqname
    if original_seqname != name
        @warn "Sequence identifier $original_seqname is taken; using $name instead."
    end

    return name
end

"""
    _annotate_seqname_changes!(disambiguator::OnlineSequenceNameDisambiguator, annotations::Annotations)

Adds `"OriginalSeqName"` annotations for all disambiguated sequence names.

For each sequence name that was changed (i.e., disambiguated), this function
adds an annotation associating the new name with its original input name.

Returns the updated `annotations` object.
"""
function _annotate_seqname_changes!(
    disambiguator::OnlineSequenceNameDisambiguator,
    annotations::Annotations,
)
    for (new_name, original_seqname) in disambiguator.new2old
        if new_name != original_seqname
            # add the new name to the annotations
            setannotsequence!(annotations, new_name, "OriginalSeqName", original_seqname)
        end
    end
    annotations
end

"""
    _disambiguate_seqnames!(ids::Vector{String}, annotations::Annotations; fail_on_duplicate_seqnames=false)

Takes a list of sequence identifiers (`ids`) and disambiguates them in-place,
ensuring that all names are unique by appending suffixes as needed.

Also annotates all renamed sequences with their original names under the key
`"OriginalSeqName"` in the provided `annotations` object.

Returns a tuple: the updated list of unique IDs and the updated annotations.
With `fail_on_duplicate_seqnames = true`, throw `ArgumentError` on a repeated input name.
"""
function _disambiguate_seqnames!(
    ids::Vector{String},
    annotations::Annotations;
    fail_on_duplicate_seqnames::Bool = false,
)
    disambiguator = OnlineSequenceNameDisambiguator()
    for i in eachindex(ids)
        ids[i] = _disambiguate_seqname!(
            disambiguator,
            ids[i];
            fail_on_duplicate_seqnames = fail_on_duplicate_seqnames,
        )
    end
    _annotate_seqname_changes!(disambiguator, annotations)
    return ids, annotations
end

"""
Reject a repeated sequence identifier within an alignment block before recording it.
"""
function _check_unique_seqname!(seen::Set{String}, id)
    id in seen && throw(ArgumentError("Duplicate sequence identifier: $(repr(id))."))
    push!(seen, id)
    nothing
end

# NamedArray{Residue,2} and AnnotatedMultipleSequenceAlignment generation
# -----------------------------------------------------------------------

function _ids_ordered_dict(ids, nseq::Int)
    dict = OrderedDict{String,Int}()
    sizehint!(dict, length(ids))
    for (i, id) in enumerate(ids)
        dict[id] = i
    end
    @assert length(dict) == nseq "There are less unique sequence identifiers than sequences."
    return dict
end

function _colnumber_ordered_dict(nres::Int)
    dict = OrderedDict{String,Int}()
    sizehint!(dict, nres)
    for i = 1:nres
        dict[string(i)] = i
    end
    return dict
end

function _generate_named_array(SEQS, IDS)::NamedResidueMatrix{Array{Residue,2}}
    nseq, nres = _get_msa_size(SEQS)
    msa = _convert_to_matrix_residues(SEQS, (nseq, nres))
    NamedResidueMatrix{Array{Residue,2}}(
        msa,
        (_ids_ordered_dict(IDS, nseq), _colnumber_ordered_dict(nres)),
        ("Seq", "Col"),
    )
end

function _generate_annotated_msa(
    annot::Annotations,
    IDS::Vector{String},
    SEQS,
    keepinserts,
    generatemapping,
    useidcoordinates,
    deletefullgaps,
)
    if keepinserts
        _keepinserts!(SEQS, annot)
    end
    from_hcat = getannotfile(annot, "HCat", "") != ""
    if generatemapping
        N = length(IDS)
        N > 0 || throw(ErrorException("There are no sequence in the alingment!"))
        first_seq_name = IDS[1]
        if getannotsequence(annot, first_seq_name, "SeqMap", "") != ""
            @warn("""
            The file already has sequence mappings annotations. 
            MIToS will replace those annotations as you have set generatemapping to true. 
            Set generatemapping to false to use the mapping annotations of the file.
            """)
        end
        if useidcoordinates && hascoordinates(first_seq_name)
            MSA, MAP = _to_msa_mapping(SEQS, IDS)
        else
            MSA, MAP = _to_msa_mapping(SEQS)
            setnames!(MSA, IDS, 1)
        end
        # vcat prefixed ColMap annotations won't cause problems here
        if getannotfile(annot, "ColMap", "") != ""
            mssg = if from_hcat
                """
                The file came from an MSA concatenation and has column annotations.
                The information about the column numbers before concatenation will be lost 
                because of the generatemapping keyword argument.
                """
            else
                "The file already has column annotations. ColMap will be replaced."
            end
            @warn """
            $mssg You can use generatemapping=false to keep the file mapping annotations.
            """
        end
        setannotfile!(annot, "NCol", string(size(MSA, 2)))
        setannotfile!(annot, "ColMap", join(vcat(1:size(MSA, 2)), ','))
        for i = 1:N
            setannotsequence!(annot, IDS[i], "SeqMap", MAP[i])
        end
    else
        MSA = _generate_named_array(SEQS, IDS)
        # we do not deal with vcat prefixed ColMap or HCat annotations to avoid that 
        # the column names reflect only one of the concatenated alignments
        colmap = getannotfile(annot, "ColMap", "")
        cols = if colmap != ""
            map(String, split(colmap, ','))
        else
            String[]
        end
        if !isempty(cols)
            if from_hcat
                msas = map(String, split(getannotfile(annot, "HCat"), ','))
                setnames!(MSA, String["$(m)_$c" for (m, c) in zip(msas, cols)], 2)
            else
                setnames!(MSA, cols, 2)
            end
        end
    end
    msa = AnnotatedMultipleSequenceAlignment(MSA, annot)
    if deletefullgaps
        deletefullgapcolumns!(msa)
    end
    msa
end

# Unsafe: It doesn't check sequence lengths
# Use it after _pre_read... calling _check_seq_...
function _strings_to_matrix_residue_unsafe(seqs::Vector{String}, deletefullgaps::Bool)
    msa = _convert_to_matrix_residues(seqs, _get_msa_size(seqs))
    if deletefullgaps
        return (deletefullgapcolumns(msa))
    end
    msa
end

# Delete Full of Gap Columns
# ==========================

# Function to get the columns to keep, i.e., those containing at least one non-gap residue
function _columns_to_keep(msa::AbstractMatrix{Residue})
    Bool[any(!=(GAP), view(msa, :, i)) for i in axes(msa, 2)]
end

_columns_to_keep(msa::NamedArray) = _columns_to_keep(getarray(msa))

_columns_to_keep(msa::AbstractMultipleSequenceAlignment) = _columns_to_keep(msa.matrix)

"""
Deletes columns with 100% gaps, this columns are generated by inserts.
"""
function deletefullgapcolumns!(
    msa::AbstractMultipleSequenceAlignment,
    annotate::Bool = true,
)
    mask = _columns_to_keep(msa)
    number = ncolumns(msa) - sum(mask)
    if number != 0
        annotate && annotate_modification!(
            msa,
            string(
                "deletefullgaps!  :  Deletes ",
                number,
                " columns full of gaps (inserts generate full gap columns on MIToS ",
                "because lowercase and dots are not allowed)",
            ),
        )
        filtercolumns!(msa, mask, annotate)
    end
    msa
end

function deletefullgapcolumns(msa::AbstractMatrix{Residue})
    mask = _columns_to_keep(msa)
    number = size(msa, 2) - sum(mask)
    if number != 0
        return (filtercolumns(msa, mask))
    end
    msa
end

function deletefullgapcolumns(msa::AbstractMultipleSequenceAlignment, annotate::Bool = true)
    deletefullgapcolumns!(copy(msa)::AbstractMultipleSequenceAlignment, annotate)
end

@doc """
`parse_file(io, format[, output]; generatemapping, useidcoordinates, deletefullgaps, fail_on_duplicate_seqnames=false)`

The keyword argument `generatemapping` (`false` by default) indicates if the mapping of the
sequences ("SeqMap") and columns ("ColMap") and the number of columns in the original MSA
("NCol") should be generated and saved in the annotations. If `useidcoordinates` is `true`
(default: `false`) the sequence IDs of the form "ID/start-end" are parsed and used for
determining the start and end positions when the mappings are generated. `deletefullgaps`
(`true` by default) indicates if columns 100% gaps (generally inserts from a HMM) must be
removed from the MSA.

Set `fail_on_duplicate_seqnames = true` to throw `ArgumentError` containing the repeated
sequence identifier. The default (`false`) preserves disambiguation with warnings and
`"OriginalSeqName"` annotations where supported. This option is available for all built-in
MSA and sequence formats, including `AnnotatedFASTASequences`, through `parse_file` and
`read_file`, regardless of the output type. Raw formats generate unique numeric IDs.

For `Stockholm` and `Clustal`, strict mode checks sequence names within each alignment
block. Empty lines separate blocks; Clustal conservation lines also end a block.
Repeated names in later blocks are continuation fragments and remain valid. `eachmsa`
checks each alignment independently. Annotation lines do not count as sequence records.
""" parse_file

# Keepinserts
# ===========

"""
Function to keep insert columns in `parse_file`. It uses the first sequence to generate the
"Aligned" annotation, and after that, convert all the characters to uppercase.
"""
function _keepinserts!(SEQS, annot)
    aligned = map(SEQS[1]) do char
        isuppercase(char) || char == '-' ? '1' : '0'
    end
    setannotcolumn!(annot, "Aligned", aligned)
    map!(uppercase, SEQS, SEQS)
end

# Print inserts
# =============

_get_aligned_columns(msa::AnnotatedAlignedObject) = getannotcolumn(msa, "Aligned", "")
_get_aligned_columns(msa::AbstractMatrix{Residue}) = ""

function _format_inserts(seq::String, aligned::String, keep_insert_gaps::Bool = true)
    if isempty(aligned)
        return seq
    end
    formatted = Char[]
    for (aln, res) in zip(aligned, seq)
        if aln == '1'
            push!(formatted, res)
        else
            if res == '-'
                keep_insert_gaps && push!(formatted, '.')
            else
                push!(formatted, lowercase(res))
            end
        end
    end
    join(formatted)
end

# Parse for MSA formats
# =====================

"""
Load sequences, requesting annotations only for an annotated MSA output.
"""
function _load_sequences(io, format::Type{<:MSAFormat}, ::Type{T}; kwargs...) where {T}
    create_annotations = T === AnnotatedMultipleSequenceAlignment
    _load_sequences(io, format; create_annotations = create_annotations, kwargs...)
end

"""
Construct an MSA with the requested output type and parsing options. `loaded_sequences`
contains sequence names, sequences and annotations.
"""
function _parse_msa(
    loaded_sequences::Tuple,
    output::Type{AnnotatedMultipleSequenceAlignment};
    generatemapping::Bool = false,
    useidcoordinates::Bool = false,
    deletefullgaps::Bool = true,
    keepinserts::Bool = false,
)::AnnotatedMultipleSequenceAlignment
    IDS, SEQS, annot = loaded_sequences
    _check_seq_len(IDS, SEQS)
    _generate_annotated_msa(
        annot,
        IDS,
        SEQS,
        keepinserts,
        generatemapping,
        useidcoordinates,
        deletefullgaps,
    )
end

function _parse_msa(
    loaded_sequences::Tuple,
    output::Type{NamedResidueMatrix{Array{Residue,2}}};
    deletefullgaps::Bool = true,
)::NamedResidueMatrix{Array{Residue,2}}
    IDS, SEQS, _ = loaded_sequences
    _check_seq_len(IDS, SEQS)
    msa = _generate_named_array(SEQS, IDS)
    if deletefullgaps
        return deletefullgapcolumns(msa)
    end
    msa
end

function _parse_msa(
    io::Union{IO,AbstractString},
    format::Type{<:MSAFormat},
    output::Type{MultipleSequenceAlignment};
    deletefullgaps::Bool = true,
    fail_on_duplicate_seqnames::Bool = false,
)::MultipleSequenceAlignment
    # Reuse public named-matrix parsers, including those supplied by custom formats.
    options = fail_on_duplicate_seqnames ? (; fail_on_duplicate_seqnames = true) : (;)
    msa = parse_file(
        io,
        format,
        NamedResidueMatrix{Array{Residue,2}};
        deletefullgaps = deletefullgaps,
        options...,
    )
    MultipleSequenceAlignment(msa)
end

function _parse_msa(
    loaded_sequences::Tuple,
    output::Type{Matrix{Residue}};
    deletefullgaps::Bool = true,
)::Matrix{Residue}
    IDS, SEQS, _ = loaded_sequences
    _check_seq_len(IDS, SEQS)
    _strings_to_matrix_residue_unsafe(SEQS, deletefullgaps)
end

function _parse_msa(
    io::Union{IO,AbstractString},
    format::Type{F},
    output::Type{T};
    fail_on_duplicate_seqnames::Bool = false,
    kwargs...,
) where {F<:MSAFormat,T}
    # Preserve loaders for custom formats that do not accept the new keyword.
    options = fail_on_duplicate_seqnames ? (; fail_on_duplicate_seqnames = true) : (;)
    loaded_sequences = _load_sequences(io, format, output; options...)
    _parse_msa(loaded_sequences, output; kwargs...)
end

function Utils.parse_file(
    io::Union{IO,AbstractString},
    format::Type{F},
    output::Type{T};
    kwargs...,
) where {F<:MSAFormat,T}
    _parse_msa(io, format, output; kwargs...)
end

function Utils.parse_file(
    io::Union{IO,AbstractString},
    format::Type{T};
    generatemapping::Bool = false,
    useidcoordinates::Bool = false,
    deletefullgaps::Bool = true,
    keepinserts::Bool = false,
    fail_on_duplicate_seqnames::Bool = false,
)::AnnotatedMultipleSequenceAlignment where {T<:MSAFormat}
    options = fail_on_duplicate_seqnames ? (; fail_on_duplicate_seqnames = true) : (;)
    parse_file(
        io,
        format,
        AnnotatedMultipleSequenceAlignment;
        generatemapping = generatemapping,
        useidcoordinates = useidcoordinates,
        deletefullgaps = deletefullgaps,
        keepinserts = keepinserts,
        options...,
    )
end
