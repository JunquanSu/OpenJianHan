module JuliaOperatorSpacing

using JuliaFormatter

# JuliaFormatter 2.14.0 is pinned in the development environment because this
# pass uses its internal concrete-syntax helpers; no runtime package needs it.
const Syntax = JuliaFormatter.JuliaSyntax

export space_binary_operators, space_binary_operators!, syntax_without_locations

"""
Remove parser line-location metadata when comparing two syntax trees.

Unlike `Base.remove_linenums!`, this also removes top-level `LineNumberNode`s.
All expressions, symbols, literals, and macro arguments remain in the comparison.
"""
syntax_without_locations(value) = value
function syntax_without_locations(expression::Expr)
    Expr(
        expression.head,
        (
            syntax_without_locations(argument) for
            argument in expression.args if !(argument isa LineNumberNode)
        )...,
    )
end

function is_binary_operator_node(node)
    Syntax.haschildren(node) || return false
    # These forms also appear in imports, ranges, and qualified names, where
    # the formatter's generic binary-operator helper expects a different tree.
    string(Syntax.kind(node)) in (":", "::", ".") && return false
    Syntax.is_prefix_op_call(node) && return false
    Syntax.is_postfix_op_call(node) && return false
    JuliaFormatter.Shims.is_function_call(node) && return false
    JuliaFormatter.is_binary(node) ||
        JuliaFormatter.is_chain(node) ||
        JuliaFormatter.is_short_function_def(node) ||
        string(Syntax.kind(node)) == "comparison"
end

"""
Collect byte ranges of actual infix operators, including assignments.

The concrete syntax tree distinguishes `a - b` from `-b`, and matrix columns
from subtraction. Colons, field access, and type annotations keep Julia's
conventional compact spelling. The parser retains comments and string literals,
so their contents are never searched with text substitutions.
"""
function operator_ranges!(ranges, node, byte_offset)
    Syntax.haschildren(node) || return ranges
    children = Syntax.children(node)
    offsets = Int[]
    offset = byte_offset
    for child in children
        push!(offsets, offset)
        offset += Syntax.span(child)
    end

    if is_binary_operator_node(node)
        indices = JuliaFormatter.source_operator_indices(node)
        # Dotted/update operators such as `.+=` have several adjacent tokens.
        # Add spaces around the complete operator rather than inside it.
        index = 1
        while index <= length(indices)
            last_index = index
            while last_index < length(indices) &&
                  indices[last_index + 1] == indices[last_index] + 1
                last_index += 1
            end
            first_child = indices[index]
            last_child = indices[last_index]
            first_byte = offsets[first_child]
            last_byte = offsets[last_child] + Syntax.span(children[last_child]) - 1
            push!(ranges, first_byte:last_byte)
            index = last_index + 1
        end
    end

    for (child, offset) in zip(children, offsets)
        operator_ranges!(ranges, child, offset)
    end
    ranges
end

"""
    space_binary_operators(source) -> String

Insert conventional spaces around binary operators without changing the AST.
This supplies missing spaces before JuliaFormatter 2.14, whose default style
otherwise preserves compact operator spelling. Unary signs, numeric literals,
matrix structure, comments, and strings are preserved.

The returned text is parsed and compared with the original before it can be
written. An unexpected syntax change throws instead of modifying a file.
"""
function space_binary_operators(source::AbstractString)
    tree = Syntax.parseall(Syntax.GreenNode, source)
    ranges = operator_ranges!(UnitRange{Int}[], tree, 1)
    bytes = codeunits(source)
    insertions = Set{Int}()

    for range in ranges
        spelling = String(Vector{UInt8}(bytes[range]))
        spelling in (":", "::", ".") && continue
        before = first(range)
        after = last(range) + 1
        if before > 1 && !isspace(Char(bytes[before - 1]))
            push!(insertions, before)
        end
        if after <= length(bytes) && !isspace(Char(bytes[after]))
            push!(insertions, after)
        end
    end

    output = IOBuffer()
    for (index, byte) in enumerate(bytes)
        index in insertions && write(output, ' ')
        write(output, byte)
    end
    formatted = String(take!(output))
    original_tree = syntax_without_locations(Meta.parseall(source))
    formatted_tree = syntax_without_locations(Meta.parseall(formatted))
    original_tree == formatted_tree ||
        error("operator spacing would change Julia syntax; source was not modified")
    formatted
end

"""Apply the AST-checked spacing pass to one saved Julia source file."""
function space_binary_operators!(path::AbstractString)
    source = read(path, String)
    formatted = space_binary_operators(source)
    formatted == source || write(path, formatted)
    formatted != source
end

end
