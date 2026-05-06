clc
clear all
%% 1.绘制节点图
W=    [0     2    0    0     2     5    0     0     0     4      0       5       0       0      0      1;
       2     0    0    0     0     0    0     0     0     0      5       0       0       6      4      0;
       0     0    0    5     0     0    0     0     0     1      0       0       0       0      0      5;
       0     0    5    0     0     0    0     0     0     0      0       0       0       0      0      3;
       2     0    0    0     0     0    0     0     0     0      0       0       0       0      0      6;
       5     0    0    0     0     0    0     0     0     0      0       4       4       0      0      0;
       0     0    0    0     0     0    0     6     5     0      0       0       0       0      0      0;
       0     0    0    0     0     0    6     0     3     0      0       1       0       0      0      0;
       0     0    0    0     0     0    5     3     0     1      0       0       0       0      0      0;
       4     0    1    0     0     0    0     0     1     0      0       4       0       0      0      0; 
       0     5    0    0     0     0    0     0     0     0      0       0       0       5      3      0;
       5     0    0    0     0     4    0     1     0     4      0       0       3       0      0      0;
       0     0    0    0     0     4    0     0     0     0      0       3       0       0      0      0;
       0     6    0    0     0     0    0     0     0     0      5       0       0       0      0      0;
       0     4    0    0     0     0    0     0     0     0      3       0       0       0      0      0;
       1     0    5    3     6     0    0     0     0     0      0       0       0       0      0      0]; %H5 ok


 G = graph(W);

% 绘制图形
figure(1);

h = plot(G, 'Layout', 'force', 'NodeLabel', [],'Marker', 'o','MarkerSize', 25,'LineWidth', 2.5);
axis off
xlim([-2.85,2.65]);
ylim([-2.25,2.20]);
% 获取节点坐标
x = h.XData;
y = h.YData;

% 手动添加节点编号（居中显示）
for i = 1:16
    text(x(i), y(i), num2str(i), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 20, 'Color', 'k', 'Margin', 0.2);
end




[N,N]=size(W);
D=diag(sum(W,2));



%% 2. NGD图分解算法
K = 4;
max_iter = 20;


Dvec=zeros(K,max_iter);

% 初始化
X = zeros(N, K);

X(1,1)=2;
X(3,2)=2;
X(7,3)=2;
X(2,4)=2;

X = X + rand(N, K) * 0.1;
X = normc(X);
vtot(:,1,:)=X;
Wn=inv(D)*W;
Cohv=zeros(K,max_iter+1);
Cohv(:,1)=diag(X'*Wn*X);

for iter = 1:max_iter
    WX = Wn* X;
    Lambda = diag(diag(X' * WX));    
    Dvec(:,iter)=diag(Lambda);
    Lambda_inv = diag(1./(diag(Lambda) + 1e-8));
    X = WX * Lambda_inv;    
    X = X .* (X == max(X, [], 2)); 
    X= normc(X);
    Cohv(:,iter+1)=diag(X'*Wn*X);
    vtot(:,iter+1,:)=X;
end

%% 3. 生成子图
dv=diag(D).^0.5;
Ds=diag(dv);
W1 = Ds*X(:,1) * Lambda(1,1) * X(:,1)'*Ds;
W1=(W1+W1')/2;
W2 = Ds*X(:,2) * Lambda(2,2) * X(:,2)'*Ds; 
W2=(W2+W2')/2;
W3 = Ds*X(:,3) * Lambda(3,3) * X(:,3)'*Ds;
W3=(W3+W3')/2;
W4 = Ds*X(:,4) * Lambda(4,4) * X(:,4)'*Ds;
W4=(W4+W4')/2;


for i = 1:N
    W1(i,i) = 0; W2(i,i) = 0; W3(i,i) = 0; W4(i,i) = 0;
end


% 计算每个节点在每个子图中的度
 D1 = sum(W1)';
 D2 = sum(W2)';
 D3 = sum(W3)';
 D4 = sum(W4)';



figure(2);

% 绘制热图
imagesc(X');
colormap(parula); 
colorbar;
%caxis([0 12]);

% 设置坐标轴属性
set(gca, 'XTick', 1:N, 'XTickLabel', 1:N, ...
         'YTick', 1:4, 'YTickLabel', {'1', '2', '3', '4'}, ...
         'FontSize', 12, ...
         'XTickLabelRotation', 0); % 确保横坐标标签不倾斜

xlabel('Vertex label', 'FontSize', 14);
ylabel('Clustering label', 'FontSize', 14);

box on;
h = colorbar;
h.Label.String = 'Degree Value';
h.Label.FontSize = 12;
%h.Label.FontWeight = 'bold';

% 确保图形显示正常
axis normal;

%%
indx=[2,3,4,5,7,1,6,10,12,13,8,9,11,14,15,16];
for i=1:N
    for j=1:N
        W1r(i,j)=W1(indx(i),indx(j));
    end
end

figure(3),imagesc(W1r);colorbar;% set(gca, 'XTick', [2,3,4,5,7,1,6,10,12,13,8,9,11,14,15,16], 'YTick', [2,3,4,5,7,1,6,12,10,8,9,11,13,14,15]);
axis off

%%
indx=[1,2,6,7,8,9,3,4,5,16,10,11,12,13,14,15];
for i=1:N
    for j=1:N
        W2r(i,j)=W2(indx(i),indx(j));
    end
end

figure(4),imagesc(W2r);colorbar;% set(gca, 'XTick', indx=[1,2,6,7,8,9,3,4,5,16,10,11,12,13,14,15];, 'YTick', [2,3,4,5,7,1,6,12,10,8,9,11,13,14,15]);
axis off

%%
indx=[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16];
for i=1:N
    for j=1:N
        W3r(i,j)=W3(indx(i),indx(j));
    end
end

figure(5),imagesc(W3r);colorbar;% set(gca, 'XTick', [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16];, 'YTick', [2,3,4,5,7,1,6,12,10,8,9,11,13,14,15]);
axis off
%%
indx=[1,3,4,5,6,7,2,11,14,15,8,9,10,12,13,16];
for i=1:N
    for j=1:N
        W4r(i,j)=W4(indx(i),indx(j));
    end
end

figure(6),imagesc(W4r);colorbar;% set(gca, 'XTick', [1,3,4,5,6,7,2,11,14,15,8,9,10,12,13,16], 'YTick', [2,3,4,5,7,1,6,12,10,8,9,11,13,14,15]);
axis off

%%plot subgraph centers


for i=1:N
    
 figure(7); plot(0:max_iter,vtot(i,1:max_iter +1,1),'.-','LineWidth',1,'MarkerSize',20),hold on;
figure(8);    plot(0:max_iter,vtot(i,1:max_iter +1,2),'.-','LineWidth',1,'MarkerSize',20),hold on;
figure(9);    plot(0:max_iter,vtot(i,1:max_iter +1,3),'.-','LineWidth',1,'MarkerSize',20),hold on;
 figure(10);    plot(0:max_iter,vtot(i,1:max_iter +1,4),'.-','LineWidth',1,'MarkerSize',20),hold on;
end
figure(7),xlim([0,20]),ylim([-0.1,1]),xlabel('Iteration number'),ylabel('Inverse distance');hold off
figure(8),xlim([0,20]),ylim([-0.1,1]),xlabel('Iteration number'),ylabel('Inverse distance');hold off
figure(9),xlim([0,20]),ylim([-0.1,1]),xlabel('Iteration number'),ylabel('Inverse distance');hold off
figure(10),xlim([0,20]),ylim([-0.1,1]),xlabel('Iteration number'),ylabel('Inverse distance');hold off

%%
figure(11);
for i=1:K
    plot(0:max_iter,Cohv(i,:),'.-','LineWidth',1,'MarkerSize',20);hold on;
end
grid on; hold off, legend('subgraph 1 cohesiveness','subgraph 2 cohesiveness','subgraph 3 cohesiveness','subgraph 4 cohesiveness');
xlabel('Iteration number'),ylabel('Subgraph cohesiveness');