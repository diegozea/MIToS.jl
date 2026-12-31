struct A3M <: MSAFormat end
struct A2M <: MSAFormat end

# A3M sequences are ASCII: insertions are lowercase letters or dots.
@inline _a3m_insert_byte(b::UInt8) = (b == UInt8('.')) || (UInt8('a') <= b <= UInt8('z'))
@inline _a3m_match_byte(b::UInt8) = (b == UInt8('-')) || (UInt8('A') <= b <= UInt8('Z'))

function _a3m_has_insert_residues(SEQS)
    for seq in SEQS
        for b in codeunits(seq)
            _a3m_insert_byte(b) && return true
        end
    end
    false
end

function _add_insert_gaps!(SEQS)
    isempty(SEQS) && return SEQS
    # No lowercase letters or dots means no insert columns to expand.
    _a3m_has_insert_residues(SEQS) || return SEQS

    nseq = length(SEQS)
    cursor = ones(Int, nseq)
    seq_len = Vector{Int}(undef, nseq)
    outs = Vector{Vector{UInt8}}(undef, nseq)
    for i = 1:nseq
        seq_len[i] = ncodeunits(SEQS[i])
        outs[i] = Vector{UInt8}()
        sizehint!(outs[i], seq_len[i])
    end

    # Walk alignment columns left to right and append each output byte once.
    while true
        any_alive = false
        is_insert = false
        for i = 1:nseq
            if cursor[i] <= seq_len[i]
                any_alive = true
                if _a3m_insert_byte(codeunits(SEQS[i])[cursor[i]])
                    is_insert = true
                    break
                end
            end
        end
        any_alive || break

        if is_insert
            for i = 1:nseq
                if cursor[i] > seq_len[i]
                    push!(outs[i], UInt8('.'))
                else
                    b = codeunits(SEQS[i])[cursor[i]]
                    if _a3m_match_byte(b)
                        push!(outs[i], UInt8('.'))
                    else
                        push!(outs[i], b)
                        cursor[i] += 1
                    end
                end
            end
        else
            for i = 1:nseq
                if cursor[i] <= seq_len[i]
                    push!(outs[i], codeunits(SEQS[i])[cursor[i]])
                    cursor[i] += 1
                end
            end
        end
    end

    for i = 1:nseq
        SEQS[i] = String(outs[i])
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
