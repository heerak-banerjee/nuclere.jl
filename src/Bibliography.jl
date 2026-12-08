"""
    Bibliography.jl

Lightweight bibliography management for Nuclere.jl.

Provides structured bibliography handling and export functionality.
Integration point for future Bibliography.jl package usage.

Design:
- Structured Bib type with metadata (source, DOI, year, URL)
- Deduplication and sorting functions
- Export in multiple formats (plain text, BibTeX, etc.)
"""

module Bibliography

export Bib,
       dedup_bibs,
       sort_bibs,
       format_bibliography

# ============================================================================
# Bib Type
# ============================================================================

"""
    struct Bib

Structured bibliography entry.

Fields:
- `source::String` — Identifier or reference key (e.g., "PhysRevD.99.055031")
- `doi::Union{String, Nothing}` — DOI if available
- `year::Union{Int, Nothing}` — Publication year if available
- `url::Union{String, Nothing}` — URL if available
- `title::Union{String, Nothing}` — Full title if available
- `authors::Union{Vector{String}, Nothing}` — List of authors if available
"""
struct Bib
    source::String
    doi::Union{String, Nothing}
    year::Union{Int, Nothing}
    url::Union{String, Nothing}
    title::Union{String, Nothing}
    authors::Union{Vector{String}, Nothing}
end

# Convenience constructor for simple cases
Bib(source::String) = Bib(source, nothing, nothing, nothing, nothing, nothing)

# ============================================================================
# Public API
# ============================================================================

"""
    dedup_bibs(bibs::Vector{String})::Vector{String}

Deduplicate bibliography entries.

Preserves order of first occurrence. Comparison is case-insensitive on source.

Arguments:
- `bibs::Vector{String}` — Raw bibliography strings

Returns:
- `Vector{String}` — Deduplicated bibliography
"""
function dedup_bibs(bibs::Vector{String})::Vector{String}
    seen = Set{String}()
    result = String[]
    
    for bib in bibs
        # Normalize for comparison (case-insensitive)
        normalized = lowercase(strip(bib))
        
        if !in(normalized, seen)
            push!(seen, normalized)
            push!(result, bib)  # Keep original case
        end
    end
    
    return result
end

"""
    sort_bibs(bibs::Vector{String})::Vector{String}

Sort bibliography entries in canonical order.

Sorts lexicographically by source identifier (case-insensitive).

Arguments:
- `bibs::Vector{String}` — Bibliography entries

Returns:
- `Vector{String}` — Sorted bibliography
"""
function sort_bibs(bibs::Vector{String})::Vector{String}
    return sort(bibs; by=lowercase)
end

"""
    merge_bibs(bib_lists::Vector{Vector{String}})::Vector{String}

Merge multiple bibliography lists with deduplication and sorting.

Combines bibliography from multiple sources, removes duplicates,
and sorts in canonical order.

Arguments:
- `bib_lists::Vector{Vector{String}}` — Multiple bibliography lists

Returns:
- `Vector{String}` — Merged, deduplicated, sorted bibliography

Example:
```julia
bib1 = ["PhysRevD.99.055031"]
bib2 = ["PhysRevD.99.055031", "arXiv:1505.03117"]
merged = merge_bibs([bib1, bib2])
# → ["arXiv:1505.03117", "PhysRevD.99.055031"]
```
"""
function merge_bibs(bib_lists::Vector{Vector{String}})::Vector{String}
    combined = vcat(bib_lists...)
    return sort_bibs(dedup_bibs(combined))
end

"""
    format_bibliography(bibs::Vector{String}, format::Symbol)::String

Format bibliography for export.

Converts bibliography entries to specified format for publication/documentation.

Arguments:
- `bibs::Vector{String}` — Bibliography entries
- `format::Symbol` — Format (`:plain`, `:bibtex`, `:markdown`)

Returns:
- `String` — Formatted bibliography

Supported formats:
- `:plain` — Plain text, one per line
- `:bibtex` — BibTeX-style (simple; assumes standard format of sources)
- `:markdown` — Markdown list format

Example:
```julia
bibs = ["PhysRevD.99.055031", "arXiv:1505.03117"]
println(format_bibliography(bibs, :markdown))
# → "- arXiv:1505.03117\\n- PhysRevD.99.055031"
```
"""
function format_bibliography(bibs::Vector{String}, format::Symbol)::String
    isempty(bibs) && return ""
    
    if format == :plain
        return join(bibs, "\n")
    
    elseif format == :markdown
        return join(["- $bib" for bib in bibs], "\n")
    
    elseif format == :bibtex
        # Simple BibTeX format; assumes sources are already formatted
        return join(["@article{$(sanitize_bibtex_key(bib)),\\n  note = \\\"$bib\\\"\\n}" 
                     for bib in bibs], "\n\n")
    
    else
        error("Unsupported bibliography format: :$format. Supported: :plain, :markdown, :bibtex")
    end
end

"""
    parse_bibliography(bib_string::String)::Vector{String}

Parse a bibliography string into individual entries.

Handles common separators (newlines, commas, semicolons).

Arguments:
- `bib_string::String` — Raw bibliography string

Returns:
- `Vector{String}` — Individual bibliography entries
"""
function parse_bibliography(bib_string::String)::Vector{String}
    # Split on common separators and filter empty
    entries = split(bib_string, r"[\n,;]+")
    return filter(!isempty, strip.(entries))
end

# ============================================================================
# Internal Helpers
# ============================================================================

"""
    sanitize_bibtex_key(source::String)::String

Create a valid BibTeX key from a source identifier.

Removes special characters and converts to lowercase.
"""
function sanitize_bibtex_key(source::String)::String
    # Replace special characters with underscores, lowercase
    return replace(lowercase(source), r"[^a-z0-9]" => "_")
end

end  # module Bibliography
