# --- vertex identity --------------------------------------------------------
_qkey(::Planar, p, q) = (round(Int, GI.x(p) / q), round(Int, GI.y(p) / q), 0)
_qkey(::Spherical, p, q) = (v = _v(p); (round(Int, v[1] / q), round(Int, v[2] / q), round(Int, v[3] / q)))

function GridInterface.fallback_vertex_table(m::Manifold, grid)
    n = ncells(grid)
    q = 1e-9
    if m isa Planar
        e = GridInterface.grid_extent(grid)
        q *= max(e.X[2] - e.X[1], e.Y[2] - e.Y[1])
    end
    P = GridInterface.Vertices._pointtype(grid)
    points = P[]
    index = Dict{NTuple{3,Int},Int}()
    cell_ptr = Vector{Int}(undef, n + 1)
    cell_verts = Int[]; cell_corner = Int[]
    cell_ptr[1] = 1
    for i in 1:n
        k0 = length(cell_verts) + 1
        for (k, p) in enumerate(check_ring(m, cell_corners(grid, i)))
            v = get!(index, _qkey(m, p, q)) do
                push!(points, p)
                length(points)
            end
            # a repeated corner (the pole of a lon/lat cell) is one vertex, listed once
            length(cell_verts) >= k0 && cell_verts[end] == v && continue
            push!(cell_verts, v); push!(cell_corner, k)
        end
        if length(cell_verts) > k0 && cell_verts[end] == cell_verts[k0]
            pop!(cell_verts); pop!(cell_corner)
        end
        cell_ptr[i+1] = length(cell_verts) + 1
    end
    nv = length(points)
    incid = [Int[] for _ in 1:nv]
    for i in 1:n, k in cell_ptr[i]:cell_ptr[i+1]-1
        push!(incid[cell_verts[k]], i)
    end
    _pn(cp, cv, c, v) = (r = cp[c]:cp[c+1]-1; k = findfirst(j -> cv[j] == v, r);
        L = length(r); (cv[r[mod1(k - 1, L)]], cv[r[mod1(k + 1, L)]]))
    # A point where only two cells meet, inside the grid (H3 class III bends,
    # densification points) is not a vertex: drop it and renumber.
    keep = trues(nv)
    for v in 1:nv
        length(incid[v]) == 2 || continue
        a, b = incid[v]
        pa = _pn(cell_ptr, cell_verts, a, v); pb = _pn(cell_ptr, cell_verts, b, v)
        (pa[1] == pb[2] && pb[1] == pa[2]) && (keep[v] = false)
    end
    if !all(keep)
        newid = cumsum(keep)
        points = points[keep]
        cv = Int[]; cc = Int[]; cp = similar(cell_ptr); cp[1] = 1
        for i in 1:n
            for k in cell_ptr[i]:cell_ptr[i+1]-1
                keep[cell_verts[k]] || continue
                push!(cv, newid[cell_verts[k]]); push!(cc, cell_corner[k])
            end
            cp[i+1] = length(cv) + 1
        end
        cell_verts, cell_corner, cell_ptr, incid = cv, cc, cp, incid[keep]
        nv = length(points)
    end
    vert_ptr = Vector{Int}(undef, nv + 1)
    vert_cells = Int[]
    isopen = falses(nv)
    vert_ptr[1] = 1
    for v in 1:nv
        cs = unique(incid[v])
        pn = [_pn(cell_ptr, cell_verts, c, v) for c in cs]
        # closed iff every cell's next edge is another cell's previous edge
        start = findfirst(k -> !any(q -> q[1] == pn[k][2], pn), eachindex(cs))
        if start === nothing && length(cs) >= 3
            az = [_azimuth(m, points[v], cell_centroid(grid, c)) for c in cs]
            append!(vert_cells, cs[sortperm(az)])
        else
            isopen[v] = true
            start === nothing && (start = 1)
            order = Int[start]
            while length(order) < length(cs)
                k = findfirst(q -> q[2] == pn[order[end]][1], pn)
                (k === nothing || k in order) && break
                push!(order, k)
            end
            length(order) < length(cs) && append!(order, setdiff(eachindex(cs), order))
            append!(vert_cells, cs[order])
        end
        vert_ptr[v+1] = length(vert_cells) + 1
    end
    return GridInterface.Vertices.VertexTable{P}(points, cell_ptr, cell_verts, cell_corner,
        vert_ptr, vert_cells, isopen)
end
