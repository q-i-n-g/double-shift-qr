%求出非对称实矩阵进行实schur分解Q'TQ,并求出其特征值
%支持不同的位移策略：'double'（双重步位移），'single'（单位移），'none'（无位移）
function [i,A,Q,L] = QR_nonsymmetric_with_shift(A, shift_type)
if nargin < 2
    shift_type = 'double'; % 默认使用双重步位移
end

n = length(A);
L=[];%特征值数组，当前为空
if(n==1)%若矩阵为1阶，直接返回
    return
end
[A,P] = hesseborg(A);%对矩阵A进行上hessenborg化
Q = P;%得到正交矩阵
m = n;
for i = 1:10000%最大迭代次数限制
    [A,m,l] = judge(A,m);%判断收敛性，并将已经收敛的置零
    if(m<=1)%m<=1时，整个矩阵为拟上三角矩阵，完成，退出
        return
    else
        if(m-l+1>2)%若待处理的不可约的hessenborg阵维数大于2，采用相应的QR迭代
            % 根据位移策略选择相应的函数
            switch shift_type
                case 'double'
                    [P,A(l:m,l:m)]=double_QR(A(l:m,l:m));
                case 'single'
                    [P,A(l:m,l:m)]=double_QR_single_shift(A(l:m,l:m));
                case 'none'
                    [P,A(l:m,l:m)]=double_QR_no_shift(A(l:m,l:m));
                otherwise
                    error('Unknown shift type: %s. Use ''double'', ''single'', or ''none''.', shift_type);
            end
            Q(l:m,:) = P*Q(l:m,:);%更新Q
            %更新A
            if(l>1)
                A(1:l-1,l:m)=A(1:l-1,l:m)*P';
            end
            if(m+1<=n)
                A(l:m,m+1:n) = P*A(l:m,m+1:n);
            end
        else%若待处理的不可约的hessenborg阵维数等于2，特殊处理
           [A(l:m,l:m),m,P,L]=one_QR(A(l:m,l:m),m,L);
           if(P == eye(2))%若正交矩阵为单位阵，不用更新(特征值为复数的情况)
               ;
           else
               Q(l:m,:) = P*Q(l:m,:);%更新Q
               %更新A
               if(l>1)
                   A(1:l-1,l:m)=A(1:l-1,l:m)*P';
               end
               if(m+1<=n)
                   A(l:m,m+1:n) = P*A(l:m,m+1:n);
               end
           end
        end
    end
end
end

