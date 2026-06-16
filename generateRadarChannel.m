function [H_r,AoD,AoA]=generateRadarChannel(Path_num,tx_r,rx)
    % imaginary=1j;
    % H_r=zeros(rx,tx_r);
    % for i=1:Path_num
    %     n=0:tx_r-1;
    %     AoD(i)=rand*120-60;
    %     % aAoDbsirs=1/sqrt(tx_r)*exp(imaginary*n*pi*sin(2*pi*theta));%产生发射信号（天线）的方位角，可以认为是随机的
    %     aAoD=exp(imaginary*n*pi*sind(AoD(i)));%产生发射信号（天线）的方位角，可以认为是随机的
    %     n=0:rx-1;
    %     AoA(i)=rand*120-60;
    %     % aAoAbsirs=1/sqrt(rx)*exp(imaginary*n*pi*sin(2*pi*theta));
    %     aAoA=exp(imaginary*n*pi*sind(AoA(i)));
    %     LoS=rand*aAoA'*aAoD;
    %     H_r=H_r+LoS;
    % end
    imaginary = 1j;
H_r = zeros(rx, tx_r);
AoD_list = []; % 存储已生成的AoD角度
AoA_list = []; % 存储已生成的AoA角度

for i = 1:Path_num
    % 生成AoD角度，确保与已有角度相差至少15度
    valid_AoD = false;
    while ~valid_AoD
        temp_AoD = rand*120 - 60;
        valid_AoD = true;
        for existing_AoD = AoD_list
            if abs(temp_AoD - existing_AoD) < 10
                valid_AoD = false;
                break;
            end
        end
        if valid_AoD
            AoD(i) = temp_AoD;
            AoD_list = [AoD_list, temp_AoD];
        end
    end
    
    % 生成AoA角度，确保与已有角度相差至少15度
    valid_AoA = false;
    while ~valid_AoA
        temp_AoA = rand*120 - 60;
        valid_AoA = true;
        for existing_AoA = AoA_list
            if abs(temp_AoA - existing_AoA) < 10
                valid_AoA = false;
                break;
            end
        end
        if valid_AoA
            AoA(i) = temp_AoA;
            AoA_list = [AoA_list, temp_AoA];
        end
    end
    
    % 生成天线阵列响应
    n = 0:tx_r-1;
    aAoD = exp(imaginary*n*pi*sind(AoD(i)));
    
    n = 0:rx-1;
    aAoA = exp(imaginary*n*pi*sind(AoA(i)));
    
    LoS = rand*aAoA'*aAoD;
    H_r = H_r + LoS;
end
end