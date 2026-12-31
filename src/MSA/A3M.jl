struct A3M <: MSAFormat end
struct A2M <: MSAFormat end

# A3M insertions are ASCII lowercase letters or dots. Other characters, including
# non-ASCII residues, stay in match columns.
_is_a3m_insert(res::Char) = ('a' <= res <= 'z') || res == '.'

function _add_insert_gaps!(SEQS)
    isempty(SEQS) && return SEQS
    # Work on characters so multibyte residues are not split by byte indexing.
    chars = collect.(SEQS)
    seq_len = length.(chars)
    ncol = maximum(seq_len)
    j = 1
    is_insert = false
    while j <= ncol
        for i = 1:length(chars)
            if j <= seq_len[i]
                res = chars[i][j]
                if _is_a3m_insert(res)
                    is_insert = true
                    break
                end
            end
        end
        if is_insert
            for i = 1:length(chars)
                seq = chars[i]
                if j > seq_len[i]
                    push!(chars[i], '.')
                    seq_len[i] += 1
                else
                    res = seq[j]
                    if isuppercase(res) || res == '-'
                        insert!(chars[i], j, '.')
                        seq_len[i] += 1
                    end
                end
            end
            ncol = maximum(seq_len)
        end
        is_insert = false
        j += 1
    end
    for i in eachindex(SEQS)
        SEQS[i] = String(chars[i])
    end
    SEQS
end

function _load_sequences(
    io::Union{IO,AbstractString},
    format::Type{A3M};
    create_annotations::Bool = false,
)
    IDS, SEQS = _pre_readfasta(io)
    _check_seq_and_id_number(IDS, SEQS)
    # Equal-length rows can still place insertions in different columns, so always
    # expand insert gaps. Length checks after loading catch remaining mismatches.
    SEQS = _add_insert_gaps!(SEQS)
    annot = Annotations()
    _disambiguate_seqnames!(IDS, annot)
    return IDS, SEQS, annot
end

# A2M is similar to FASTA but uses lowercase letters and dots for inserts. In the A2M 
# format, all sequences have the same length. Since MIToS handles the inserts, we can load 
# it as FASTA. However, I will use the A3M parser instead of the FASTA parser to ensure 
# the file can be read correctly if the user confuses A2M with A3M.
_load_sequences(io::Union{IO,AbstractString}, format::Type{A2M}) = _load_sequences(io, A3M)

# Print A3M
# =========

function Utils.print_file(
    io::IO,
    msa::AbstractMatrix{Residue},
    format::Union{Type{A3M},Type{A2M}},
)
    seqnames = sequencenames(msa)
    aligned = _get_aligned_columns(msa)
    for i = 1:nsequences(msa)
        seq = stringsequence(msa, i)
        # A2M uses dots for gaps aligned to insertions, but A3M can avoid them
        keep_insert_gaps = format === A2M
        formatted_seq = _format_inserts(seq, aligned, keep_insert_gaps)
        println(io, ">", seqnames[i])
        println(io, formatted_seq)
    end
end
