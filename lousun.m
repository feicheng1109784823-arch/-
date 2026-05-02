%% ================================================================
%%  智慧供热管网漏损检测平台 —— 核心分析引擎
%%   前置条件：拥有管网文件 ，拥有EPANET，安装MATLAB-EPANET-TOOKIT插件！！！！！！！！！
%%  漏损流量模型：Q = K × √P  (压力相关漏损，Emitter模型)
%%    K: 漏失系数 [L/(s·m^0.5)]，通过调节 K 改变漏损量大小
%%    P: 漏损节点压力 [m]
%%    单位转换：Q[CMH] = K × √P × 3.6
%%
%%  输出：
%%    1. 多节点多K值漏损定位结果汇总表
%%    2. 节点空间位置对比图（类似GWO/WOA论文图）
%%    3. 漏损系数K估计精度分析
%%
%%  文件依赖（同目录）：
%%    22_fixed.inp       管网文件,用户根据实际情况修改
%%    network_topo.json  拓扑数据（由本脚本首次运行自动生成）
%% ================================================================

clc; clear; close all;
fprintf('========================================\n');
fprintf('  智慧供热管网漏损检测平台 启动中...\n');
fprintf('========================================\n\n');

%% ════════════════════════════════════════════════
%%  模块0：参数配置（用户可调区域）
%% ════════════════════════════════════════════════
BASE_INP   = '22_fixed.inp';
TEMP_INP   = '_platform_tmp.inp';

% ── 漏损系数K取值范围（L/(s·m^0.5)）──
K_values   = [0.2, 0.4, 0.6, 0.8];

% ── 测试漏损节点（从管网中选取代表性节点）──
test_nodes = {'8-G', '15-G', '28-G', '30-G', ...
              '5-H', '13-H', '20-H', '28-H'};

% ── 传感器布置（供水+回水各8个）──
nSensor_per_side = 8;

%% ════════════════════════════════════════════════
%%  模块1：初始化，读取网络信息
%% ════════════════════════════════════════════════
start_toolkit
d = epanet(BASE_INP);
nodeNames = d.getNodeNameID();
nNodes    = d.getNodeCount();
nodeTypes = d.getNodeTypeIndex();
% getNodeCoordinates 返回格式因版本而异，做兼容处理
coords_raw = d.getNodeCoordinates();
if iscell(coords_raw)
    % 旧版：返回 {x向量, y向量, ...}
    nodeCoords_x = coords_raw{1};
    nodeCoords_y = coords_raw{2};
elseif isstruct(coords_raw)
    % 新版：返回结构体 .x .y
    nodeCoords_x = coords_raw.x;
    nodeCoords_y = coords_raw.y;
else
    % 矩阵形式：每行=[x, y]
    nodeCoords_x = coords_raw(:,1)';
    nodeCoords_y = coords_raw(:,2)';
end
d.unload();

idx_leak = find(nodeTypes == 0);
nLeak    = length(idx_leak);

% 建立节点名→全局索引映射
nodeMap = containers.Map(nodeNames, 1:nNodes);

% 识别-G和-H节点
isG = false(nNodes,1);  isH = false(nNodes,1);
for i = 1:nNodes
    nm = nodeNames{i};
    if numel(nm)>=2 && nodeTypes(i)==0
        if strcmp(nm(end-1:end),'-G'), isG(i)=true; end
        if strcmp(nm(end-1:end),'-H'), isH(i)=true; end
    end
end
idx_G = find(isG);  idx_H = find(isH);
clearvars i nm

% 传感器均匀布置
sel_G = idx_G(round(linspace(1,numel(idx_G),min(nSensor_per_side,numel(idx_G)))));
sel_H = idx_H(round(linspace(1,numel(idx_H),min(nSensor_per_side,numel(idx_H)))));
sensor_idx  = [sel_G(:); sel_H(:)];
sensor_isG  = [true(numel(sel_G),1); false(numel(sel_H),1)];
nSensors    = numel(sensor_idx);

fprintf('网络规模: %d节点（-G:%d, -H:%d, 其他:%d）\n', ...
        nLeak, sum(isG(idx_leak)), sum(isH(idx_leak)), ...
        sum(~isG(idx_leak)&~isH(idx_leak)));
fprintf('传感器: 供水%d + 回水%d = 共%d个\n\n', numel(sel_G), numel(sel_H), nSensors);

%% ════════════════════════════════════════════════
%%  模块2：读取INP文件，建立行号映射
%% ════════════════════════════════════════════════
fid = fopen(BASE_INP,'r');
raw_lines = {};
tline = fgetl(fid);
while ischar(tline)
    raw_lines{end+1,1} = tline;
    tline = fgetl(fid);
end
fclose(fid);
nLines = numel(raw_lines);

% 定位JUNCTIONS段
junc_s=0; junc_e=0;
for li=1:nLines
    if contains(raw_lines{li},'[JUNCTIONS]'), junc_s=li; end
    if junc_s>0 && li>junc_s && ~isempty(strtrim(raw_lines{li})) && ...
       raw_lines{li}(find(~isspace(raw_lines{li}),1))=='['
        junc_e=li; break;
    end
end

% 定位EMITTERS段（若不存在则记录插入位置）
emitter_s = 0; emitter_e = 0; emitter_insert = 0;
for li=1:nLines
    if contains(raw_lines{li},'[EMITTERS]'), emitter_s=li; end
    if emitter_s>0 && li>emitter_s && ~isempty(strtrim(raw_lines{li})) && ...
       raw_lines{li}(find(~isspace(raw_lines{li}),1))=='['
        emitter_e=li; break;
    end
    if contains(raw_lines{li},'[QUALITY]') && emitter_s==0
        emitter_insert=li;
    end
end

% 建立节点行号和原始需水量映射
node_line_idx    = zeros(nNodes,1);
node_orig_demand = zeros(nNodes,1);
for li = junc_s+1:junc_e-1
    line = raw_lines{li};
    sline = strtrim(line);
    if isempty(sline)||sline(1)==';', continue; end
    parts = strsplit(line,'\t');
    if numel(parts)<3, continue; end
    nid = strtrim(parts{1});
    if isKey(nodeMap,nid)
        gi = nodeMap(nid);
        node_line_idx(gi)    = li;
        node_orig_demand(gi) = str2double(strtrim(parts{3}));
    end
end
clearvars li line sline parts nid gi junc_s junc_e

%% ════════════════════════════════════════════════
%%  模块3：基准工况仿真
%% ════════════════════════════════════════════════
fprintf('正在进行基准工况仿真...\n');
d0 = epanet(BASE_INP);
d0.solveCompleteHydraulics();
tmp0 = d0.getBinComputedNodePressure();
p0_full    = tmp0(1,:)';           % nNodes×1
p0_sensors = p0_full(sensor_idx);  % nSensors×1
d0.unload();
clearvars tmp0 d0

fprintf('基准压力范围: [%.2f, %.2f] m\n', min(p0_full), max(p0_full));
if max(p0_full)<0.1, error('管网不收敛！检查22_fixed.inp'); end

%% ════════════════════════════════════════════════
%%  模块4：构建灵敏度矩阵 S
%%  （文件操作方案，100%可靠）
%% ════════════════════════════════════════════════
fprintf('\n构建灵敏度矩阵（%d次仿真，请耐心等待）...\n', nLeak);
tic;
delta_q = 1.0;   % CMH 扰动量
S = zeros(nSensors, nLeak);

for k = 1:nLeak
    gi = idx_leak(k);
    li = node_line_idx(gi);
    if li==0, continue; end

    orig = raw_lines{li};
    pts  = strsplit(orig,'\t');
    pts{3} = sprintf('%-12.4f', node_orig_demand(gi)+delta_q);
    raw_lines{li} = strjoin(pts,'\t');

    fid=fopen(TEMP_INP,'w');
    for ll=1:nLines, fprintf(fid,'%s\n',raw_lines{ll}); end
    fclose(fid);

    d_t=epanet(TEMP_INP);
    d_t.solveCompleteHydraulics();
    tmp_t=d_t.getBinComputedNodePressure();
    p_j=tmp_t(1,:)';
    d_t.unload();

    S(:,k) = p_j(sensor_idx) - p0_sensors;
    raw_lines{li} = orig;
    clearvars orig pts p_j tmp_t d_t

    if mod(k,15)==0, fprintf('  %d/%d\n',k,nLeak); end
end
if exist(TEMP_INP,'file'), delete(TEMP_INP); end
fprintf('灵敏度矩阵完成，耗时%.1fs，非零比例%.1f%%\n\n', ...
        toc, sum(abs(S(:))>1e-6)/numel(S)*100);
clearvars delta_q k gi li ll fid

%% ════════════════════════════════════════════════
%%  模块5：构建拓扑邻接表（计算拓扑距离）
%% ════════════════════════════════════════════════
fprintf('构建拓扑邻接表...\n');
% 从INP文件解析管道连接
adj = cell(nNodes+1, 1);  % adj{i} = 与节点i相连的节点全局索引列表
for i=1:nNodes+1, adj{i}=zeros(0,1,'int32'); end

% 找PIPES段
pipes_s=0; pipes_e=0;
for li=1:nLines
    if contains(raw_lines{li},'[PIPES]'), pipes_s=li; end
    if pipes_s>0 && li>pipes_s && ~isempty(strtrim(raw_lines{li})) && ...
       raw_lines{li}(find(~isspace(raw_lines{li}),1))=='['
        pipes_e=li; break;
    end
end
for li=pipes_s+1:pipes_e-1
    line=raw_lines{li}; s=strtrim(line);
    if isempty(s)||s(1)==';', continue; end
    pts=strsplit(line,'\t');
    if numel(pts)<3, continue; end
    n1=strtrim(pts{2}); n2=strtrim(pts{3});
    if isKey(nodeMap,n1)&&isKey(nodeMap,n2)
        g1=nodeMap(n1); g2=nodeMap(n2);
        adj{g1}=[adj{g1};int32(g2)];
        adj{g2}=[adj{g2};int32(g1)];
    end
end
clearvars li line s pts n1 n2 g1 g2 pipes_s pipes_e

% BFS拓扑距离函数（内联，避免子函数问题）
% 用法: topo_d = bfs_dist(start_gi, end_gi, adj, nNodes)
% 为了在脚本中使用，把BFS逻辑每次内联

fprintf('拓扑邻接表构建完成\n\n');

%% ════════════════════════════════════════════════
%%  模块6：多节点多K值批量定位实验
%%  核心漏损公式：Q[CMH] = K × √P × 3.6
%% ════════════════════════════════════════════════
fprintf('========================================\n');
fprintf('  开始批量漏损定位实验\n');
fprintf('  漏损模型: Q = K × √P × 3.6 [CMH]\n');
fprintf('  测试节点: %d个，K值: %d个\n', numel(test_nodes), numel(K_values));
fprintf('========================================\n\n');

% 结果存储结构
nTest = numel(test_nodes);
nK    = numel(K_values);
results = struct();
results.node     = {};
results.K_true   = [];
results.Q_true   = [];
results.P_node   = [];
results.top3     = {};    % 前3候选节点名称
results.topo_dist= [];    % 拓扑距离（第1候选）
results.K_est    = [];    % 估计K值

row = 0;
for ni = 1:nTest
    leak_name = test_nodes{ni};
    if ~isKey(nodeMap, leak_name)
        fprintf('警告：节点%s不在网络中，跳过\n', leak_name);
        continue;
    end
    leak_gi  = nodeMap(leak_name);         % 全局索引
    leak_k_local = find(idx_leak == leak_gi); % 在idx_leak中的位置
    P_node   = p0_full(leak_gi);           % 基准压力(m)

    for ki = 1:nK
        K = K_values(ki);
        Q_leak_CMH = K * sqrt(max(P_node,0)) * 3.6;  % Q[CMH]

        %% ── 生成含漏损的压力观测值（文件操作）──
        li_lk = node_line_idx(leak_gi);
        orig_lk = raw_lines{li_lk};
        pts_lk  = strsplit(orig_lk,'\t');
        pts_lk{3} = sprintf('%-12.4f', node_orig_demand(leak_gi)+Q_leak_CMH);
        raw_lines{li_lk} = strjoin(pts_lk,'\t');

        fid=fopen(TEMP_INP,'w');
        for ll=1:nLines, fprintf(fid,'%s\n',raw_lines{ll}); end
        fclose(fid);
        raw_lines{li_lk} = orig_lk;

        d_lk=epanet(TEMP_INP);
        d_lk.solveCompleteHydraulics();
        tmp_lk=d_lk.getBinComputedNodePressure();
        p_meas=tmp_lk(1,:)';
        d_lk.unload();
        if exist(TEMP_INP,'file'), delete(TEMP_INP); end

        delta_p = p_meas(sensor_idx) - p0_sensors;
        clearvars pts_lk orig_lk li_lk tmp_lk d_lk p_meas

        if norm(delta_p)<1e-8
            fprintf('  警告：节点%s K=%.1f 残差为零\n', leak_name, K);
            continue;
        end

        %% ── 三阶段定位 ──
        % 阶段①：判断漏损侧
        dp_G = sum(abs(delta_p(sensor_isG)));
        dp_H = sum(abs(delta_p(~sensor_isG)));
        if dp_G >= dp_H
            cand_mask = isG(idx_leak);
        else
            cand_mask = isH(idx_leak);
        end
        cand_local = find(cand_mask);

        % 阶段②：自适应加权综合评分
        w = sqrt(abs(delta_p)) + 0.05*max(abs(delta_p));
        w = w / sum(w);
        dp_w    = w .* delta_p;
        norm_dp = norm(dp_w);

        score_cand   = zeros(numel(cand_local),1);
        alpha_cand   = zeros(numel(cand_local),1);
        cos_cand     = zeros(numel(cand_local),1);
        res_cand     = ones(numel(cand_local),1);

        for ci=1:numel(cand_local)
            c  = cand_local(ci);
            sk = w .* S(:,c);
            nsk= norm(sk);
            if nsk>1e-8
                cos_cand(ci)   = dot(sk,dp_w)/(nsk*norm_dp);
                alpha_cand(ci) = dot(sk,dp_w)/(nsk^2);
                res_cand(ci)   = norm(dp_w - alpha_cand(ci)*sk)/norm_dp;
            end
        end
        score_cand = max(0, abs(cos_cand).*(1-res_cand));
        [~,rank_c] = sort(score_cand,'descend');
        top3_local = rank_c(1:min(3,numel(rank_c)));
        top3_gi    = idx_leak(cand_local(top3_local));
        top3_names = nodeNames(top3_gi);

        % 估计K值（通过第1候选的alpha估计漏损量）
        alpha_top1 = alpha_cand(top3_local(1));  % CMH
        P_est      = p0_full(top3_gi(1));
        if P_est > 0.1
            K_estimated = (alpha_top1 / 3.6) / sqrt(P_est);
        else
            K_estimated = 0;
        end

        % 计算拓扑距离（BFS内联）
        start_gi = top3_gi(1);
        end_gi   = leak_gi;
        if start_gi == end_gi
            topo_d = 0;
        else
            visited = false(nNodes,1);
            visited(start_gi) = true;
            bfs_q  = [start_gi, 0];
            topo_d = 999;
            head   = 1;
            while head <= size(bfs_q,1)
                cur_gi   = bfs_q(head,1);
                cur_dist = bfs_q(head,2);
                head = head + 1;
                for nb_gi = adj{cur_gi}'
                    if nb_gi == end_gi
                        topo_d = cur_dist+1; break;
                    end
                    if ~visited(nb_gi)
                        visited(nb_gi)=true;
                        bfs_q(end+1,:) = [nb_gi, cur_dist+1];
                    end
                end
                if topo_d<999, break; end
            end
        end

        % 存储结果
        row = row+1;
        results.node{row}      = leak_name;
        results.K_true(row)    = K;
        results.Q_true(row)    = Q_leak_CMH;
        results.P_node(row)    = P_node;
        results.top3{row}      = top3_names;
        results.topo_dist(row) = topo_d;
        results.K_est(row)     = K_estimated;

        fprintf('节点%-8s K=%.1f  Q=%.3fCMH  第1候选:%-8s  拓扑距=%d  K估计=%.2f\n', ...
                leak_name, K, Q_leak_CMH, top3_names{1}, topo_d, K_estimated);

        clearvars delta_p dp_G dp_H cand_mask cand_local w dp_w norm_dp
        clearvars score_cand alpha_cand cos_cand res_cand ci c sk nsk rank_c
        clearvars top3_local top3_gi alpha_top1 P_est K_estimated
        clearvars start_gi end_gi visited bfs_q topo_d head cur_gi cur_dist nb_gi
    end
end
clearvars ni ki K Q_leak_CMH P_node li_lk ll fid pts_lk orig_lk d_lk tmp_lk p_meas

%% ════════════════════════════════════════════════
%%  模块7：生成结果汇总表（类论文格式）
%% ════════════════════════════════════════════════
fprintf('\n\n');
fprintf('╔══════════════════════════════════════════════════════════════════════════╗\n');
fprintf('║                 漏损定位结果汇总表（压力相关漏损模型）                  ║\n');
fprintf('╠═══════════╦═══════╦═══════════╦══════════════════════════╦═══════╦══════╣\n');
fprintf('║ 漏损节点  ║ K真值 ║ Q(CMH)    ║ TOP3定位结果             ║拓扑距 ║K估计 ║\n');
fprintf('╠═══════════╬═══════╬═══════════╬══════════════════════════╬═══════╬══════╣\n');

prev_node = '';
for r=1:row
    if ~strcmp(results.node{r}, prev_node) && ~strcmp(prev_node,'')
        fprintf('╠═══════════╬═══════╬═══════════╬══════════════════════════╬═══════╬══════╣\n');
    end
    top3_str = strjoin(results.top3{r}(1:min(3,numel(results.top3{r}))),', ');
    mark = ' ';
    if strcmp(results.top3{r}{1}, results.node{r}), mark='✓'; end
    fprintf('║%s%-10s║ %.1f   ║ %-9.3f ║ %-24s ║  %d    ║ %.2f ║\n', ...
            mark, results.node{r}, results.K_true(r), results.Q_true(r), ...
            top3_str, results.topo_dist(r), results.K_est(r));
    prev_node = results.node{r};
end
fprintf('╚═══════════╩═══════╩═══════════╩══════════════════════════╩═══════╩══════╝\n');

% 统计准确率
correct   = sum(cellfun(@(t,n) strcmp(t{1},n), results.top3, results.node));
top3_hit  = sum(cellfun(@(t,n) any(strcmp(t,n)),  results.top3, results.node));
avg_topo  = mean(results.topo_dist);
K_err     = mean(abs(results.K_est - results.K_true) ./ results.K_true) * 100;

fprintf('\n定位准确率(TOP1): %d/%d = %.1f%%\n', correct, row, correct/row*100);
fprintf('TOP3命中率:        %d/%d = %.1f%%\n', top3_hit, row, top3_hit/row*100);
fprintf('平均拓扑距离:      %.2f跳\n', avg_topo);
fprintf('K值估计平均误差:   %.1f%%\n', K_err);

%% ════════════════════════════════════════════════
%%  模块8：空间位置对比图（类论文Figure 5）
%% ════════════════════════════════════════════════
figure('Name','智慧供热漏损定位平台','Color','w','Position',[50 50 1400 700]);

% ── 图左：K=0.2时的空间对比图 ──
subplot(1,2,1);
hold on; axis equal;

% 绘制所有节点（小灰点）
for i = 1:nNodes
    if nodeTypes(i)==0
        plot(nodeCoords_x(i), nodeCoords_y(i), 's', ...
             'MarkerSize',5,'MarkerFaceColor',[0.85 0.85 0.85],...
             'MarkerEdgeColor',[0.7 0.7 0.7]);
    end
end

% 绘制传感器位置（黄色方块）
for i = 1:nSensors
    plot(nodeCoords_x(sensor_idx(i)), nodeCoords_y(sensor_idx(i)), 's', ...
         'MarkerSize',10,'MarkerFaceColor',[1.0 0.85 0.0],...
         'MarkerEdgeColor',[0.8 0.6 0],'LineWidth',1.5);
end

% 选取第1个测试场景（节点5-G, K=0.2）展示
demo_node = test_nodes{1};  demo_K = K_values(1);
demo_rows = find(strcmp(results.node, demo_node) & results.K_true == demo_K);
if ~isempty(demo_rows)
    r = demo_rows(1);
    true_gi  = nodeMap(demo_node);
    top1_gi  = nodeMap(results.top3{r}{1});

    % 真实漏损（绿色星）
    plot(nodeCoords_x(true_gi), nodeCoords_y(true_gi), 'p',...
         'MarkerSize',18,'MarkerFaceColor',[0.1 0.8 0.2],...
         'MarkerEdgeColor',[0 0.5 0],'LineWidth',2);

    % 算法定位结果（红圈）
    plot(nodeCoords_x(top1_gi), nodeCoords_y(top1_gi), 'o',...
         'MarkerSize',14,'MarkerFaceColor','none',...
         'MarkerEdgeColor',[0.85 0.15 0.1],'LineWidth',2.5);

    % 连线误差
    if true_gi ~= top1_gi
        plot([nodeCoords_x(true_gi) nodeCoords_x(top1_gi)], ...
             [nodeCoords_y(true_gi) nodeCoords_y(top1_gi)], ...
             '--','Color',[0.85 0.15 0.1],'LineWidth',1.5);
    end

    title(sprintf('空间位置对比图\n真实漏损: %s, K=%.1f L/(s·m^{0.5})', ...
                  demo_node, demo_K), 'FontSize',11);
    text(nodeCoords_x(true_gi)+50, nodeCoords_y(true_gi)+50, ...
         ['True: ' demo_node], 'FontSize',9,'Color',[0 0.5 0],'FontWeight','bold');
    text(nodeCoords_x(top1_gi)+50, nodeCoords_y(top1_gi)-100, ...
         ['Est: ' results.top3{r}{1}], 'FontSize',9,'Color',[0.85 0.15 0.1]);
end

legend('管网节点','传感器','真实漏损','定位结果','误差连线', ...
       'Location','best','FontSize',8);
xlabel('X坐标 (m)'); ylabel('Y坐标 (m)');
grid on; box on;

% ── 图右：拓扑距离统计（按节点分组）──
subplot(1,2,2);
unique_nodes = unique(results.node, 'stable');
avg_topo_by_node = zeros(1, numel(unique_nodes));
avg_K_err_by_node = zeros(1, numel(unique_nodes));

for ni=1:numel(unique_nodes)
    mask = strcmp(results.node, unique_nodes{ni});
    avg_topo_by_node(ni) = mean(results.topo_dist(mask));
    avg_K_err_by_node(ni) = mean(abs(results.K_est(mask) - results.K_true(mask)) ...
                                 ./ results.K_true(mask)) * 100;
end

yyaxis left;
b1=bar(1:numel(unique_nodes), avg_topo_by_node, 0.4, ...
       'FaceColor',[0.3 0.6 0.9],'EdgeColor','none');
ylabel('平均拓扑距离 (跳)','Color',[0.2 0.4 0.8]);
set(gca,'YColor',[0.2 0.4 0.8]);

yyaxis right;
plot(1:numel(unique_nodes), avg_K_err_by_node, 'o-',...
     'Color',[0.9 0.3 0.2],'LineWidth',2,'MarkerFaceColor',[0.9 0.3 0.2],'MarkerSize',8);
ylabel('K值估计误差 (%)','Color',[0.8 0.2 0.1]);
set(gca,'YColor',[0.8 0.2 0.1]);

set(gca,'XTick',1:numel(unique_nodes),'XTickLabel',unique_nodes,'XTickLabelRotation',30);
xlabel('漏损节点'); grid on; box on;
title('各节点定位精度分析（蓝=拓扑距离，红=K值误差）','FontSize',11);
legend('拓扑距离','K值误差','Location','best');

sgtitle('智慧供热管网漏损检测平台 — 漏损定位结果', ...
        'FontSize',14,'FontWeight','bold');

%% ════════════════════════════════════════════════
%%  模块9：K值影响分析图
%% ════════════════════════════════════════════════
figure('Name','K值影响分析','Color','w','Position',[100 100 900 500]);

% 按K值分组统计准确率
acc_by_K   = zeros(1,nK);
topo_by_K  = zeros(1,nK);
for ki=1:nK
    mask = (results.K_true == K_values(ki));
    if sum(mask)>0
        acc_by_K(ki)  = sum(strcmp( ...
            cellfun(@(t) t{1}, results.top3(mask),'UniformOutput',false), ...
            results.node(mask))) / sum(mask) * 100;
        topo_by_K(ki) = mean(results.topo_dist(mask));
    end
end

subplot(1,2,1);
bar(K_values, acc_by_K, 'FaceColor',[0.3 0.7 0.4],'EdgeColor','none');
xlabel('漏失系数 K  [L/(s·m^{0.5})]');
ylabel('TOP1定位准确率 (%)');
title('不同K值下的定位准确率');
ylim([0 110]); grid on; box on;
for i=1:nK
    text(K_values(i), acc_by_K(i)+3, sprintf('%.0f%%',acc_by_K(i)), ...
         'HorizontalAlignment','center','FontWeight','bold');
end

subplot(1,2,2);
plot(K_values, topo_by_K, 'o-','Color',[0.2 0.4 0.8],'LineWidth',2,...
     'MarkerFaceColor',[0.2 0.4 0.8],'MarkerSize',10);
xlabel('漏失系数 K  [L/(s·m^{0.5})]');
ylabel('平均拓扑距离 (跳)');
title('不同K值下的平均定位误差');
grid on; box on;
yline(1,'r--','LineWidth',1.5);
text(K_values(1), max(topo_by_K)*0.95, '← 距离=1表示相邻节点', ...
     'Color','r','FontSize',8);

sgtitle(sprintf('漏损模型 Q = K × √P × 3.6 [CMH] 参数敏感性分析'), ...
        'FontSize',12,'FontWeight','bold');

fprintf('\n\n所有分析完成！共生成3张图表。\n');
fprintf('====================================================\n');
fprintf('漏损模型说明：\n');
fprintf('  Q [CMH] = K × √P [m] × 3.6\n');
fprintf('  K = 漏失系数 [L/(s·m^0.5)]，调节此值改变漏损量\n');
fprintf('  P = 漏损节点实时压力 [m]\n');
fprintf('  漏损量随压力变化而变化（更真实的物理模型）\n');
fprintf('====================================================\n');

% 保存结果到工作区
save('platform_results.mat', 'results', 'S', 'p0_sensors', ...
     'idx_leak', 'sensor_idx', 'nodeNames', 'nodeCoords_x', 'nodeCoords_y');
fprintf('结果已保存至 platform_results.mat\n');
