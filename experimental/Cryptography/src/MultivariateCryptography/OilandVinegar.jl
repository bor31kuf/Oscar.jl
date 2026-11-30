struct OilVinegar
    gf::Int
    mul_tab::Matrix{UInt8}
    inv_tab::Vector{UInt8}
    
    n::Int
    o::Int
    v::Int

end


@inline gf_mul(oilvinegar::OilVinegar, a::Integer, b::Integer) =
    oilvinegar.mul_tab[Int(a)+1, Int(b)+1]

@inline gf_inv(oilvinegar::OilVinegar, a::Integer) = oilvinegar.inv_tab[Int(a)+1]

#matrix multiplication in gf
function gf_mtx_mul(oilvinegar::OilVinegar, A::Matrix{UInt8}, B::Matrix{UInt8})::Matrix{UInt8}
    rows_a, cols_a = size(A)
    rows_b, cols_b = size(B)
    
    @assert cols_a == rows_b "columns of A must equal rows of B"
    
    C = zeros(UInt8, rows_a, cols_b) 
    
    for i in 1:rows_a
        for j in 1:cols_b
            sum = 0x00
            for k in 1:cols_a
                prod = gf_mul(oilvinegar, A[i, k], B[k, j])
                sum = sum ⊻ prod
            end
            C[i, j] = sum
        end
    end
    
    return C
end

function gf_mtx_mul(oilvinegar::OilVinegar,A::Matrix{UInt8},s::UInt8)

    rows_a, cols_a = size(A)

    C = zeros(UInt8, rows_a, cols_a) 

    for i in 1:rows_a
        for j in 1:cols_a
            C[i, j] = gf_mul(oilvinegar,s,A[i,j])
        end
    end
        
    return C 

end 

#matrix addition in gf
function gf_mtx_add(oilvinegar::OilVinegar,A::Matrix{UInt8},B::Matrix{UInt8})
    rows_a, cols_a = size(A)
    rows_b, cols_b = size(B)
    
    @assert cols_a == cols_b && rows_a == rows_b "A and B must have the same dimension"

    C = zeros(UInt8, rows_a, cols_b) 

    for i in 1:rows_a
        for j in 1:cols_a
            C[i,j] = A[i,j] ⊻ B[i,j]
        end
    end

    return C
end



function gauss_solve(oilvinegar::OilVinegar, l::Matrix{UInt8}, c::Vector{UInt8},h::Int)
    w = h + 1
    m = [zeros(UInt8, w) for _ in 1:h]
    for j in 1:h
        for i in 1:h
            m[j][i] = l[i,j]
        end
        m[j][w] = c[j]
    end

    for i in 1:h
        j = i
        while m[j][i] == 0
            j += 1
            if j > h
                return nothing
            end
        end
        if i != j
            for k in 1:w
                m[i][k] ⊻= m[j][k]
            end
        end
        x = gf_inv(oilvinegar, m[i][i])
        for k in 1:w
            m[i][k] = gf_mul(oilvinegar, m[i][k], x)
        end
        for j in 1:h
            x = m[j][i]
            if j != i
                for k in 1:w
                    m[j][k] ⊻= gf_mul(oilvinegar, m[i][k], x)
                end
            end
        end
    end

    return [m[i][w] for i in 1:h]
end

function independency(A_Pk::Vector{Matrix{UInt8}},b_Pk::Vector{Matrix{UInt8}},c_Pk::Vector{UInt8},oilvinegar::OilVinegar)
    n, m= size(A_Pk[1])
    m = length(A_Pk)
    A= zeros(UInt8,n*n+n+1,m)

    for i=1:m 
        for j=1:n 
            for k=1:n
                row = n*(j-1)+k 
                A[row,i] = A_Pk[i][j,k] 
            end
        end
        for j=1:n 
           row = n*n+j 
           A[row,i] = b_Pk[i][j] 
        end
        row = n*n+n+1
        A[row,i] = c_Pk[i]
    end 
    return has_full_rank!(A,oilvinegar)
end

function has_full_rank!(A::Matrix{UInt8},oilvinegar::OilVinegar)
    nrows, ncols = size(A)

    for col in 1:ncols
        piv = col
        while piv <= nrows && A[piv, col] == 0
            piv += 1
        end
        if piv > nrows
            return false
        end

        if piv != col
            for k in col:ncols
                A[col, k], A[piv, k] = A[piv, k], A[col, k]
            end
        end

        inv_p = gf_inv(oilvinegar, A[col, col])
        for k in col:ncols
            A[col, k] = gf_mul(oilvinegar, A[col, k], inv_p)
        end

        for row in 1:nrows
            if row != col && A[row, col] != 0
                factor = A[row, col]
                for k in col:ncols
                    A[row, k] ⊻= gf_mul(oilvinegar, A[col, k], factor)
                end
            end
        end
    end

    return true
end 

#random element in gf
function gf_rand(oilvinegar::OilVinegar)::UInt8
    if oilvinegar.gf  == 16
        # GF(16): only 0 to 15
        return UInt8(rand(0:15))
    elseif oilvinegar.gf == 256
        # GF(256): full byte
        return rand(UInt8)
    else 
        return nothing
    end
end

#random invertible matrix
function gf_rand_mtx(oilvinegar::OilVinegar,n::Int)
    A = zeros(UInt8, n, n)
    for i in 1:n
        for j in i:n
            A[i,j] = gf_rand(oilvinegar)
        end 
    end
    return A 
end 

#generates randomly a matrix,where the coefficients are the quadratic coefficients of the oil and vinegar polynomial
#n is the size of the matrix
function gf_rand_mtx_ov(oilvinegar::OilVinegar)
    A = zeros(UInt8, oilvinegar.n, oilvinegar.n)
    for i in oilvinegar.v+1:oilvinegar.v+oilvinegar.o
        for j in 1:oilvinegar.v
            A[i,j] = gf_rand(oilvinegar)
        end 
    end 
    for i =1:oilvinegar.v
        for j =1:oilvinegar.v 
            if j <= i
                A[i,j] = gf_rand(oilvinegar)
            end 
        end 
    end
    return A
end
function instantiate_oilvinegar(gf::Int,o::Int, v::Int)
    @req gf == 16 || gf == 256 "gf must be 16 or 256, got $gf"

    mul_tab, inv_tab = Oscar._field_tables(gf)
    return OilVinegar(gf,mul_tab,inv_tab,o+v,o,v)
end 

function instantiate_balanced_oilvinegar(gf::Int,o::Int)
    @req gf==16 || gf==256 "gf must be 16 or 256, got $gf"

    mul_tab, inv_tab = Oscar._field_tables(gf)
    return OilVinegar(gf,mul_tab,inv_tab,2*o,o,o)
end


function keygen(oilvinegar::OilVinegar)
 
    #generating the affine bijection
    S_1 = gf_rand_mtx(oilvinegar,oilvinegar.n)
    while isnothing(gauss_solve(oilvinegar,S_1, zeros(UInt8,oilvinegar.n),oilvinegar.n))
        S_1 = gf_rand_mtx(oilvinegar,oilvinegar.n)
    end
    s_1 = reshape([gf_rand(oilvinegar) for i=1:oilvinegar.n],oilvinegar.n,1)


    #The Oil and Vinegar polynomials
    A_Pk, b_Pk, c_Pk = ov_polynomials(oilvinegar)
    #checking linear independency
    while independency(A_Pk,b_Pk,c_Pk,oilvinegar)== false 
        A_Pk, b_Pk, c_Pk = ov_polynomials(oilvinegar)
    end 

    Key_priv = (S_1,s_1,A_Pk,b_Pk,c_Pk)
    

    #Computation of P ∘ S_1
    A_Pk′, b_Pk′,c_Pk′ = compose_ov_polys(oilvinegar,S_1,s_1,A_Pk,b_Pk,c_Pk)


    Key_pub = (A_Pk′,b_Pk′,c_Pk′)

    return Key_pub,Key_priv
end

function ov_polynomials(oilvinegar::OilVinegar)
    A_Pk = Matrix{UInt8}[]
    b_Pk = Matrix{UInt8}[]
    c_Pk = UInt8[]

    for j=1:oilvinegar.o
        #The quadratic coefficients
        A = gf_rand_mtx_ov(oilvinegar)
        push!(A_Pk,A)
        #The linear coefficients
        b = zeros(UInt8,1,oilvinegar.n)
        for k  in oilvinegar.v+oilvinegar.o
            b[1,k] = gf_rand(oilvinegar)
        end
        push!(b_Pk,b)
        #The constant coefficient
        c = gf_rand(oilvinegar) 
        push!(c_Pk,c)
    end      
    return A_Pk,b_Pk,c_Pk
end

function compose_ov_polys(oilvinegar::OilVinegar,S_1::Matrix{UInt8},s_1::Matrix{UInt8},A_Pk::Vector{Matrix{UInt8}},b_Pk::Vector{Matrix{UInt8}},c_Pk::Vector{})
    #S_2^T A_Pk S_2:
    S_tAS = [gf_mtx_mul(oilvinegar,gf_mtx_mul(oilvinegar,Matrix(transpose(S_1)),A_Pk[i]),S_1) for i=1:length(A_Pk)]
    #b S_2:
    bS = [gf_mtx_mul(oilvinegar,b_Pk[i],S_1) for i=1:length(b_Pk)]
    #s_2 A s_2 
    sAs = [gf_mtx_mul(oilvinegar,Matrix(transpose(s_1)),gf_mtx_mul(oilvinegar,A_Pk[i],s_1)) for i=1:length(A_Pk)]
    #b s_2
    bs = [gf_mtx_mul(oilvinegar,b_Pk[i],s_1) for i=1:length(b_Pk)]
    #S_t A s  
    S_tAs  =  [gf_mtx_mul(oilvinegar,gf_mtx_mul(oilvinegar,Matrix(transpose(S_1)),A_Pk[i]),s_1) for i=1:length(A_Pk)]
    #s_t A S
    s_tAS =  [gf_mtx_mul(oilvinegar,gf_mtx_mul(oilvinegar,Matrix(transpose(s_1)),A_Pk[i]),S_1) for i=1:length(A_Pk)]
    
    #P_ = P \circ S_1:
    A_Pk′ = S_tAS 
    b_Pk′ = [reshape([bS[i][1,j] ⊻ s_tAS[i][1,j] ⊻ S_tAs[i][j,1] for j=1:oilvinegar.n],1,oilvinegar.n)  for i=1:length(b_Pk)]
    c_Pk′ = [c_Pk[i]⊻bs[i][1,1]⊻ sAs[i][1,1] for i=1:length(c_Pk)]

    return A_Pk′,b_Pk′,c_Pk′
end


function sign(oilvinegar::OilVinegar, msg::Vector{UInt8}, Key_priv)
    
    S_1 = Key_priv[1]
    s_1 = Key_priv[2]
    A_Pk = Key_priv[3]
    b_Pk = Key_priv[4]
    c_Pk = Key_priv[5]
    
    a′ = []
    while true 
        a′ =  reshape([gf_rand(oilvinegar) for i=1:oilvinegar.v],oilvinegar.v,1)
        a′_ = solve_layer(oilvinegar,A_Pk,b_Pk,c_Pk,a′,msg)
        if isnothing(a′_) == false
            
            a′=vcat(a′,a′_,zeros(UInt8,oilvinegar.n-oilvinegar.v-oilvinegar.o))
            break
        end 
    end
    c_ = [a′[i] ⊻ s_1[i] for i=1:length(s_1)] 
    c = gauss_solve(oilvinegar,Matrix(transpose(S_1)),c_,length(s_1))
    return c
end


function solve_layer(oilvinegar,A_Pk::Vector{Matrix{UInt8}},b_Pk::Vector{Matrix{UInt8}},c_Pk::Vector{UInt8},a′::Matrix{UInt8},msg::Vector{UInt8})
    # evaluate P_k at a'
    A = zeros(UInt8,oilvinegar.o,oilvinegar.o)
    b = zeros(UInt8,oilvinegar.o,1)

    for j=1:oilvinegar.o
        A_vv = A_Pk[j][1:oilvinegar.v,1:oilvinegar.v]
        A_ov = A_Pk[j][oilvinegar.v+1:oilvinegar.v+oilvinegar.o,1:oilvinegar.v]
        b_v = reshape(b_Pk[j][1:oilvinegar.v],1,oilvinegar.v)
        b_o = b_Pk[j][oilvinegar.v+1:(oilvinegar.o +oilvinegar.v)]
        #vinegar x vinegar evalutaed 
        a′A_vva′ = gf_mtx_mul(oilvinegar,gf_mtx_mul(oilvinegar,Matrix(transpose(a′)),A_vv),a′)
     
        #oil x vinegar evaluated at vinegar
        A_ova′ = gf_mtx_mul(oilvinegar,A_ov,a′)
        #linear vinegar terms evaluated
        b_va′ = gf_mtx_mul(oilvinegar,b_v,a′)
       
        b[j] = a′A_vva′[1,1] ⊻ b_va′[1,1] ⊻ c_Pk[j]

        for k=1:oilvinegar.o
           A[j,k] = A_ova′[k] ⊻ b_o[k]
        end
    end

    #finding the inverse of P_k given a'
    msg_ = [msg[j]⊻ b[j] for j=1:oilvinegar.o]
    a′_ = gauss_solve(oilvinegar,Matrix(transpose(A)),msg_,oilvinegar.o)
    if a′_ !== nothing
        
        return a′_
    end 
    return nothing

end

function verify(oilvinegar::OilVinegar, sig::Vector{UInt8}, msg::Vector{UInt8}, Key_pub)
    x = UInt8[]
    A_Pk′ = Key_pub[1]
    b_Pk′ = Key_pub[2]
    c_Pk′ = Key_pub[3]
    sig_ = reshape(sig,oilvinegar.n,1)
    for i=1:length(A_Pk′)
        a = gf_mtx_mul(oilvinegar,gf_mtx_mul(oilvinegar,Matrix(transpose(sig_)),Matrix(A_Pk′[i])),sig_)
        b = gf_mtx_mul(oilvinegar,b_Pk′[i],sig_)
        push!(x,a[1,1] ⊻ b[1,1] ⊻ c_Pk′[i])
    end 
    println(x)
    println(msg)

    if x == msg 
        return 1
    else 
        return 0           
    end 
end


