"""
Patarins attack 
"""
function C_Star_attack(c_star::C_Star,c::Vector{FqFieldElem},Key_pub)
    #generating the plaintext-ciphertext pairs for the attack
    k = (c_star.n+1)^2 +15
    x,y = plain_cipher_pairs(c_star,Key_pub,k)
    
    #Creating the coefficient matrix
    M = zero_matrix(c_star.GF,k,(c_star.n+1)^2)
    for i=1:c_star.n
        for j = 1:c_star.n 
            for l=1:k 
                M[l,(i-1)*c_star.n + j] = x[l][i]*y[l][j]
            end
        end 
    end 
    for i=1:c_star.n
        for l=1:k 
            M[l,i+c_star.n^2] = x[l][i]
            M[l,i+c_star.n^2+c_star.n] = y[l][i]
        end 
    end
    
    for l=1:k 
        M[l,c_star.n^2+2*c_star.n+1] = c_star.GF(1)
    end

    #solving for the coefficients
    ker = transpose(kernel(M,side=:right))


    L = zero_matrix(c_star.GF,size(ker)[1],c_star.n)
    b = zero_matrix(c_star.GF,size(ker)[1],1)
    for i=1:size(ker)[1]
        b_ = c_star.GF(0)
        for j=1:c_star.n
            l_ = c_star.GF(0)
            for l=1:c_star.n                
                l_+= ker[i,(j-1)*c_star.n + l]*c[l]
            end
            b_+=ker[i,j+c_star.n^2+c_star.n]*c[j]
            l_+= ker[i,j+c_star.n^2]
            L[i,j] = l_
        end
        b_+= ker[i,(c_star.n+1)^2]
        b[i] = b_
    end

    m0 = can_solve_with_solution(L,b;side=:right)[2]
    kerL  = kernel(L,side=:right)
    elems = collect(c_star.GF)
    println(size(kerL))
    
    for tup in Iterators.product(ntuple(_ -> elems, size(kerL)[2])...)
        u = collect(tup)   
        m = m0 + kerL * matrix(c_star.GF,size(kerL)[2],1, u)
        m_vec = [m[r, 1] for r in 1:c_star.n]
    
        if encrypt(c_star, m_vec, Key_pub) == c
            return m_vec
        end
    end
    return nothing

end

function plain_cipher_pairs(c_star::C_Star,Key_pub,k::Int)
    x = []
    y = []
    for i=1:k 
        x_ = rand(c_star.GF,c_star.n)
        y_ = encrypt(c_star,x_,Key_pub)
        push!(x,x_)
        push!(y,y_)
    end
    return x,y
end

