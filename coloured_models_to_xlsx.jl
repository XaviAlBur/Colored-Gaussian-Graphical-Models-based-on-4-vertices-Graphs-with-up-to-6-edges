using Oscar
using XLSX
using DataFrames

# 1. Generating the non-isomorphic models
# ----------------------------------------

# Auxiliary function to generate all the different partitions of a given set S 
# Used to generate all possible colouring options
function set_partitions(s::Vector{T}) where T
    if isempty(s); return [Vector{T}[]]; end
    elem = s[1]; rest = s[2:end]
    res = Vector{Vector{T}}[]
    for p in set_partitions(rest)
        for i in 1:length(p)
            p_copy = [copy(b) for b in p]
            push!(p_copy[i], elem)
            push!(res, p_copy)
        end
        p_copy2 = [copy(b) for b in p]
        push!(p_copy2, [elem])
        push!(res, p_copy2)
    end
    return res
end

# A subset generator that selects all the combinations of length k from arr 
# Used to select all edge subsets of size m \in {0, ..., 6} from the6 edges of the undirected K_4
function combinations(arr::Vector{T}, k::Int) where T
    if k == 0; return [T[]]; end
    if isempty(arr) || k > length(arr); return Vector{T}[]; end
    return vcat([vcat([arr[1]], c) for c in combinations(arr[2:end], k - 1)], combinations(arr[2:end], k))
end

# Iterates through every permutation in S_4, and permutes the rows and calumns of the matrix mat
# Then assigns a unique id for every vertex and edge colouring and compares the 24 matrices to return the representative
# of the isomorphism class (smallest in lexicographical order)
# It solves the graph isomorphism problem, given our definition of graph isomorphism, and it guarantees that two matrices under the same orbit
# have the same representative
function canonicalize(mat::Matrix{Int})
    best_tuple = nothing
    perms = [
        [1,2,3,4], [1,2,4,3], [1,3,2,4], [1,3,4,2], [1,4,2,3], [1,4,3,2],
        [2,1,3,4], [2,1,4,3], [2,3,1,4], [2,3,4,1], [2,4,1,3], [2,4,3,1],
        [3,1,2,4], [3,1,4,2], [3,2,1,4], [3,2,4,1], [3,4,1,2], [3,4,2,1],
        [4,1,2,3], [4,1,3,2], [4,2,1,3], [4,2,3,1], [4,3,1,2], [4,3,2,1]
    ]
    for p in perms
        perm_mat = [mat[p[i], p[j]] for i in 1:4, j in 1:4]
        v_map = Dict{Int, Int}()
        e_map = Dict{Int, Int}()
        norm_mat = zeros(Int, 4, 4)
        for i in 1:4
            c = perm_mat[i, i]
            if !haskey(v_map, c); v_map[c] = length(v_map) + 1; end
            norm_mat[i, i] = v_map[c]
        end
        for i in 1:4, j in (i+1):4
            c = perm_mat[i, j]
            if c != 0
                if !haskey(e_map, c); e_map[c] = length(e_map) + 101; end
                norm_mat[i, j] = norm_mat[j, i] = e_map[c]
            end
        end
        t = Tuple(norm_mat[i, :] for i in 1:4)
        if best_tuple === nothing || t < best_tuple
            best_tuple = t
        end
    end
    return best_tuple
end

# Generates all the 827 models and returns an array with them
function generate_827_models()
    all_edges = [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
    v_parts = set_partitions([1, 2, 3, 4])
    models = Vector{Tuple{Int, Matrix{Int}}}()
    seen = Set{Any}()

    for m in 0:6
        for edges in combinations(all_edges, m)
            e_parts = isempty(edges) ? [Vector{Tuple{Int, Int}}[]] : set_partitions(edges)
            for vp in v_parts
                v_col = Dict(v => idx for (idx, block) in enumerate(vp) for v in block)
                for ep in e_parts
                    e_col = Dict(e => idx + 100 for (idx, block) in enumerate(ep) for e in block)
                    mat = zeros(Int, 4, 4)
                    for i in 1:4; mat[i, i] = v_col[i]; end
                    for ((u, v), col) in e_col; mat[u, v] = mat[v, u] = col; end

                    canon = canonicalize(mat)
                    if !(canon in seen)
                        push!(seen, canon)
                        mat_res = zeros(Int, 4, 4)
                        for i in 1:4, j in 1:4; mat_res[i, j] = canon[i][j]; end
                        push!(models, (m, mat_res))
                    end
                end
            end
        end
    end
    sort!(models, by = x -> (x[1], Tuple(x[2][i, :] for i in 1:4)))
    return models
end

# Generates the 11-character ID: v1v2v3v4-e12e13e14e23e24e34
function format_canonical_id(mat::Matrix{Int})
    v_str = join([string(mat[i, i]) for i in 1:4])
    edge_coords = [(1,2), (1,3), (1,4), (2,3), (2,4), (3,4)]
    e_str = join([mat[i, j] == 0 ? "0" : string(mat[i, j] - 100) for (i, j) in edge_coords])
    return "$(v_str)-$(e_str)"
end


# 2. Algebraic computations & Excel (.xlsx) export
# -------------------------------------------------

function run_pipeline()
    all_models = generate_827_models()
    println("Successfully constructed $(length(all_models)) models.\n")

    s_names = ["s11", "s22", "s33", "s44", "s12", "s13", "s14", "s23", "s24", "s34"]
    s_pos_map = Dict(
        (1,1)=>1, (2,2)=>2, (3,3)=>3, (4,4)=>4,
        (1,2)=>5, (2,1)=>5, (1,3)=>6, (3,1)=>6, (1,4)=>7, (4,1)=>7,
        (2,3)=>8, (3,2)=>8, (2,4)=>9, (4,2)=>9, (3,4)=>10, (4,3)=>10
    )

    xlsx_filename = "results_827_models.xlsx"

    summary_df = DataFrame(
        model_id = String[],
        edges_m = Int[],
        kV_vertex_colors = Int[],
        kE_edge_colors = Int[],
        dim_projection = Int[],
        projection_eqs = String[],
        
        n1_is_zero = Bool[],
        n1_num_gens = Int[],
        n1_max_deg = Int[],
        n1_generators = String[],
        
        n2_is_zero = Bool[],
        n2_num_gens = Int[],
        n2_max_deg = Int[],
        n2_generators = String[],
        
        n3_is_zero = Bool[],
        n3_num_gens = Int[],
        n3_max_deg = Int[],
        n3_generators = String[]
    )

    println("Computing elimination ideals for n = 1, 2, 3...")

    for (idx, (m_count, mat)) in enumerate(all_models)
        canon_id = format_canonical_id(mat)

        color_groups = Dict{Int, Vector{Tuple{Int, Int}}}()
        for i in 1:4, j in i:4
            c = mat[i, j]
            if c != 0
                if !haskey(color_groups, c); color_groups[c] = Tuple{Int, Int}[]; end
                push!(color_groups[c], (i, j))
            end
        end

        k_V = length(Set([mat[i,i] for i in 1:4]))
        k_E = length(Set([mat[i,j] for i in 1:4 for j in (i+1):4 if mat[i,j] != 0]))
        k_dim = length(color_groups)

        
        anchored_groups = Vector{Tuple{Int, Vector{Tuple{Int, Int}}}}()
        for (_, pos_list) in color_groups
            sorted_pos = sort(pos_list, by = pos -> s_pos_map[pos])
            anchor_idx = s_pos_map[sorted_pos[1]]
            push!(anchored_groups, (anchor_idx, sorted_pos))
        end
        sort!(anchored_groups, by = x -> x[1])

        # Build Ring R with ONLY the active fixed t-variables 
        active_t_indices = [g[1] for g in anchored_groups]
        t_names = ["t$(i)" for i in active_t_indices]

        R_ring, vars_R = polynomial_ring(QQ, vcat(s_names, t_names))
        s_vars = vars_R[1:10]
        t_vars = vars_R[11:(10 + k_dim)]

        A_matrix = matrix(R_ring, [
            s_vars[1]  s_vars[5]  s_vars[6]  s_vars[7];
            s_vars[5]  s_vars[2]  s_vars[8]  s_vars[9];
            s_vars[6]  s_vars[8]  s_vars[3]  s_vars[10];
            s_vars[7]  s_vars[9]  s_vars[10] s_vars[4]
        ])

        # Projection relations 
        rels = Vector{elem_type(R_ring)}()
        for (local_idx, (_, pos_list)) in enumerate(anchored_groups)
            s_sum = zero(R_ring)
            for (i, j) in pos_list
                var_idx = s_pos_map[(i, j)]
                coeff = (i == j) ? 1 : 2
                s_sum += coeff * s_vars[var_idx]
            end
            push!(rels, t_vars[local_idx] - s_sum)
        end

        proj_str = join([string(r) for r in rels], "; ")

        row_data = Dict{Symbol, Any}(
            :model_id => canon_id,
            :edges_m => m_count,
            :kV_vertex_colors => k_V,
            :kE_edge_colors => k_E,
            :dim_projection => k_dim,
            :projection_eqs => proj_str
        )

        for n in 1:3
            I_minors = Oscar.ideal(R_ring, minors(A_matrix, n + 1))
            I_full = I_minors + Oscar.ideal(R_ring, rels)

            EI = eliminate(I_full, s_vars)
            is_zero_ideal = iszero(EI)

            num_gens = 0
            max_deg = 0
            gens_str = ""

            if !is_zero_ideal
                raw_gens = gens(EI)
                num_gens = length(raw_gens)
                max_deg = maximum(total_degree(g) for g in raw_gens)
                gens_str = join([string(g) for g in raw_gens], "; ")
            end

            row_data[Symbol("n$(n)_is_zero")] = is_zero_ideal
            row_data[Symbol("n$(n)_num_gens")] = num_gens
            row_data[Symbol("n$(n)_max_deg")] = max_deg
            row_data[Symbol("n$(n)_generators")] = gens_str
        end

        push!(summary_df, row_data)

        if idx % 100 == 0 || idx == length(all_models)
            XLSX.writetable(xlsx_filename, summary_df, overwrite=true, sheetname="Models_827")
            println("   Processed $idx / 827 models — Progress saved to '$xlsx_filename'")
        end
    end

    println("                     RESULTS SUMMARY")
    println("======================================================================")

    n1_nz = count(!, summary_df.n1_is_zero)
    n2_nz = count(!, summary_df.n2_is_zero)
    n3_nz = count(!, summary_df.n3_is_zero)

    println("Non-zero Elimination Ideals Found:")
    println("  - n = 1 (2x2 minors): $n1_nz / 827 models")
    println("  - n = 2 (3x3 minors): $n2_nz / 827 models")
    println("  - n = 3 (4x4 determinant): $n3_nz / 827 models (Expected: 1)")

    println("\nExcel File Generated Successfully: $xlsx_filename")
end

run_pipeline()