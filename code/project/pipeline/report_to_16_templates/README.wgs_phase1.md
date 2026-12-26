# wgs_phase1

这是当前按新工程体系整理后的 WGS 第一阶段项目根。它的职责很明确: 围绕 `10010_report.json` 做第一阶段结构化处理，把原始变异整理成后续 16 个模板可消费、可验证、可解释的中间证据层。

## 当前项目结构

- `data/`
  - 原始输入和知识库原料
- `wgs_phase1_pipeline/`
  - 第一阶段脚本、配置、受控 LLM 逻辑、demo 入口
- `outputs/`
  - 已生成的阶段结果和 trait 证据输出
- `docs/plans/`
  - 技术方案、阶段说明、验收说明
- `docs/visuals/`
  - 架构图、交互式演示页面
- `materials/video_context/`
  - 背景理解视频和拆帧材料

## 与服务器目录对齐关系

本地整理后的主工程根:

- `D:\project\wgs_phase1`

服务器主工程根:

- `/root/projects/wgs_phase1`

核心映射:

- `D:\project\wgs_phase1\data`
  - `/root/projects/wgs_phase1/data`
- `D:\project\wgs_phase1\wgs_phase1_pipeline`
  - `/root/projects/wgs_phase1/wgs_phase1_pipeline`
- `D:\project\wgs_phase1\outputs`
  - `/root/projects/wgs_phase1/outputs`

面向 `10010` 的用户侧阶段结果，在服务器上还有一份落地输出目录:

- `/mnt/userData/10010/wgs_phase1_outputs`

这说明当前工程存在两层结果面:

1. 项目工程输出面: `/root/projects/wgs_phase1/outputs`
2. 用户交付输出面: `/mnt/userData/10010/wgs_phase1_outputs`

## 当前开发原则

- 第一阶段先聚焦大 JSON 分块、标准化、路由和证据整理
- 知识库要前置参与，但必须可溯源、可复核
- LLM 只能做受控解释和受控复核，不能替代原始事实路由
- 新开发统一对齐到当前项目根，不再继续依赖旧的散落目录

## 本地统一入口

常用动作可以直接通过下面这个脚本执行:

- `D:\project\wgs_phase1\run_local_phase1.ps1`

示例:

```powershell
powershell -ExecutionPolicy Bypass -File D:\project\wgs_phase1\run_local_phase1.ps1 -Step normalize
powershell -ExecutionPolicy Bypass -File D:\project\wgs_phase1\run_local_phase1.ps1 -Step chunks
powershell -ExecutionPolicy Bypass -File D:\project\wgs_phase1\run_local_phase1.ps1 -Step build-demo
```

## 相关隔离

联邦学习那条线已经单独隔离到:

- `D:\project\legacy\federated_learning_line`

这样当前根目录的前线开发可以专注在 WGS 主线，不再和旧材料混在一起。
