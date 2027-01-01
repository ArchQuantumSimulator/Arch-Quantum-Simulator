// All UI strings travel with the offline edition. The engine, source text,
// equations and machine-readable export formats are language independent.
const ArchLocale = (() => {
  "use strict";

  const languages = {en: 0, zh: 1, ja: 2};
  const strings = {
    product: ["Quantum Simulator", "量子模拟器", "量子シミュレーター"],
    language: ["Language", "语言", "言語"],
    guide: ["Using Arch", "Arch 使用指南", "Arch の使い方"],
    guideTip: ["Simulator guide (?)", "使用指南 (?)", "使い方 (?)"],
    oracleTip: ["Query output addresses directly", "直接查询输出地址的振幅", "出力アドレスの振幅を直接照会"],
    oracleTitle: ["Amplitude oracle", "振幅查询", "振幅オラクル"],
    oracle: ["Oracle", "查询", "オラクル"],
    run: ["Run simulation", "运行模拟", "シミュレーション実行"],
    runShort: ["Run", "运行", "実行"],
    stop: ["Stop", "停止", "停止"],
    editor: ["Circuit editor", "量子电路编辑器", "回路エディター"],
    examples: ["Examples", "示例", "サンプル"],
    open: ["Open QASM", "打开 QASM", "QASM を開く"],
    openTip: ["Open QASM file (Ctrl+O)", "打开 QASM 文件 (Ctrl+O)", "QASM ファイルを開く (Ctrl+O)"],
    saveSource: ["Download circuit", "下载电路", "回路をダウンロード"],
    saveSourceTip: ["Download circuit (Ctrl+Shift+S)", "下载电路 (Ctrl+Shift+S)", "回路をダウンロード (Ctrl+Shift+S)"],
    source: ["OpenQASM source", "OpenQASM 源代码", "OpenQASM ソース"],
    sourceHint: ["Paste OpenQASM 2 or 3 here", "在此粘贴 OpenQASM 2 或 3 代码", "OpenQASM 2 または 3 をここに貼り付け"],
    edited: ["Edited", "已编辑", "編集済み"],
    cursor: ["Ln {0}, Col {1}", "第 {0} 行，第 {1} 列", "{0} 行 {1} 列"],
    settings: ["Simulation settings", "模拟设置", "シミュレーション設定"],
    engine: ["Engine", "引擎", "エンジン"],
    input: ["Input state", "输入态", "入力状態"],
    inputHelp: ["Input format and qubit order", "输入格式与量子比特顺序", "入力形式と量子ビットの順序"],
    bits: ["Cutwidth (bits)", "割宽（位）", "カット幅（ビット）"],
    bitsHelp: ["Spinor bit budget. 26 active bits use 1 GiB.", "Spinor 的位数上限。26 个活跃位需要 1 GiB 内存。", "Spinor のビット数の上限です。アクティブな 26 ビットで 1 GiB を使います。"],
    estimates: ["Allow estimates", "允许估算", "推定を許可"],
    matchgateRouting: ["Matchgate routing", "匹配门路由", "マッチゲートルーティング"],
    routeHelp: ["Route QASM through matchgates in polynomial time. Some circuits need phase estimates.", "将 QASM 转换为匹配门，在多项式时间内计算。部分电路需要估算相位。", "QASM をマッチゲートに変換し、多項式時間で計算します。回路によっては位相の推定が必要です。"],
    pairHint: ["Use the fast candidate search. Bosonic Pair always evaluates the amplitudes.", "使用快速候选搜索。振幅始终由 Bosonic Pair 计算。", "候補を高速に検索します。振幅の計算には常に Bosonic Pair を使います。"],
    spinorHint: ["Allow Spinor to estimate amplitudes if exact contraction is unavailable.", "无法精确收缩时，允许 Spinor 估算振幅。", "厳密な縮約ができない場合に Spinor による振幅の推定を許可します。"],
    resize: ["Editor width", "编辑器宽度", "エディターの幅"],
    circuit: ["Circuit", "量子电路", "量子回路"],
    circuitView: ["Circuit view", "电路视图", "回路の表示"],
    logical: ["Logical", "逻辑", "論理"],
    routed: ["Routed", "路由后", "配線後"],
    zoomOut: ["Zoom out", "缩小", "縮小"],
    zoomIn: ["Zoom in", "放大", "拡大"],
    resetZoom: ["Reset zoom", "重置缩放", "倍率をリセット"],
    expand: ["Expand circuit", "展开电路", "回路を全画面表示"],
    expanded: ["Expanded circuit", "展开的电路", "全画面の回路"],
    restore: ["Restore circuit", "还原电路视图", "元の表示に戻す"],
    diagram: ["Circuit diagram", "电路图", "回路図"],
    gates: ["Quantum gates", "量子门", "量子ゲート"],
    emptyCircuit: ["Run the circuit to see its gates", "运行电路以查看量子门", "回路を実行するとゲートが表示されます"],
    firstLayer: ["First visible ring layer", "当前可见的首个环形电路层", "表示中のリングの先頭レイヤー"],
    routeTip: ["Click or drag to navigate the circuit", "单击或拖动以浏览电路", "クリックまたはドラッグで回路内を移動"],
    layers: ["Layers {0}–{1}", "第 {0}–{1} 层", "レイヤー {0}–{1}"],
    diagramLabel: ["{0} circuit with {1} qubits and {2} layers", "{0}电路，{1} 个量子比特，{2} 层", "{0}回路、{1} 量子ビット、{2} 層"],
    routing: ["Routing SWAP", "路由 SWAP", "配線用 SWAP"],
    column: ["Column {0}", "第 {0} 列", "第 {0} 列"],
    layer: ["Ring layer {0}", "环形电路第 {0} 层", "リングの第 {0} 層"],
    site: ["Site {0}", "位置 {0}", "サイト {0}"],
    sites: ["Sites {0}", "位置 {0}", "サイト {0}"],
    wrap: ["Wrap edge", "首尾连边", "両端の接続"],
    qubits: ["Qubits", "量子比特", "量子ビット"],
    depth: ["Depth", "深度", "深さ"],
    depthTip: ["Layers in the routed ring", "环形路由后的层数", "リング配線後のレイヤー数"],
    swaps: ["Swaps", "交换", "スワップ"],
    swapTip: ["SWAP gates inserted by the router", "路由器插入的 SWAP 门", "配線時に挿入された SWAP ゲート"],
    hidden: ["Hidden signs", "隐藏符号", "隠れ符号"],
    factors: ["Factors", "因子", "因子"],
    results: ["Simulation results", "模拟结果", "シミュレーション結果"],
    resultView: ["Result view", "结果视图", "結果の表示"],
    amplitudes: ["Amplitudes", "振幅", "振幅"],
    positions: ["Positions", "位置", "位置"],
    polynomial: ["Polynomial", "多项式", "多項式"],
    inspect: ["Inspect address", "检查地址", "アドレスを調べる"],
    inspectTip: ["Inspect any basis address", "查看任意基态地址", "任意の基底アドレスを調べる"],
    inspectX: ["Inspect address {0}", "查看地址 {0}", "アドレス {0} を調べる"],
    copy: ["Copy current result", "复制当前结果", "現在の結果をコピー"],
    saveTip: ["Download result (Ctrl+S)", "下载结果 (Ctrl+S)", "結果をダウンロード (Ctrl+S)"],
    save: ["Download result", "下载结果", "結果をダウンロード"],
    ampDisplay: ["Amplitude display", "振幅显示方式", "振幅の表示方法"],
    table: ["Table", "表格", "表"],
    components: ["Components", "分量", "成分"],
    magnitude: ["Magnitude", "模长", "絶対値"],
    real: ["Real", "实部", "実部"],
    imaginary: ["Imaginary", "虚部", "虚部"],
    candidates: ["Amplitude candidates", "候选振幅", "振幅の候補"],
    address: ["Address", "地址", "アドレス"],
    basis: ["Basis state", "基态", "基底状態"],
    amplitude: ["Amplitude", "振幅", "振幅"],
    probability: ["Probability", "概率", "確率"],
    estAmplitude: ["Est. amplitude", "估算振幅", "推定振幅"],
    estProbability: ["Est. probability", "估算概率", "推定確率"],
    positionList: ["First 16 stored positions", "前 16 个存储位置", "先頭 16 件の格納位置"],
    position: ["Position", "位置", "位置"],
    factor: ["Stored Walsh factor", "存储的 Walsh 因子", "格納された Walsh 因子"],
    emptyResults: ["Run the circuit to see results", "运行电路以查看结果", "回路を実行すると結果が表示されます"],
    local: ["Local engine", "本地引擎", "ローカルエンジン"],
    build: ["Build {0}", "版本 {0}", "ビルド {0}"],
    drop: ["Drop a QASM file to run it", "拖放 QASM 文件以运行", "QASM ファイルをドロップして実行"],
    close: ["Close", "关闭", "閉じる"],
    probe: ["Inspect amplitude", "查看振幅", "振幅の詳細"],
    basisAddress: ["Basis address", "基态地址", "基底アドレス"],
    evaluate: ["Evaluate", "计算", "計算"],
    addressHint: ["Use decimal, 0b binary, 0x hexadecimal or 0o octal.", "可使用十进制、0b 二进制、0x 十六进制或 0o 八进制。", "10 進数、0b（2 進数）、0x（16 進数）、0o（8 進数）が使えます。"],
    oneOracle: ["Open in oracle", "在振幅查询中打开", "オラクルで開く"],
    oracleResult: ["Oracle result", "查询结果", "オラクルの結果"],
    savePhase: ["Download phase equation", "下载相位方程", "位相方程式をダウンロード"],
    walsh: ["Original Walsh sum", "原始 Walsh 和", "元の Walsh 和"],
    saveSum: ["Download expression", "下载表达式", "式をダウンロード"],
    outputAddresses: ["Output addresses", "输出地址", "出力アドレス"],
    addressLimit: ["Up to 16, in query order", "按查询顺序，最多 16 个", "照会順に最大 16 件"],
    query: ["Query", "查询", "照会"],
    copyResults: ["Copy results", "复制结果", "結果をコピー"],
    saveResults: ["Results TSV", "下载 TSV", "TSV で保存"],
    oracleResults: ["Oracle results", "振幅查询结果", "オラクルの結果"],
    indexTip: ["Original query index", "原始查询序号", "元の照会順"],
    index: ["Index", "序号", "番号"],
    aboutReader: ["About this reader", "计算方式", "計算方法について"],
    shortcuts: ["Keyboard shortcuts", "键盘快捷键", "キーボードショートカット"],
    escape: ["Close dialog or stop simulation", "关闭对话框或停止模拟", "ダイアログを閉じる、または実行を停止"],
    intro: [
      "Open a file, choose an example or enter OpenQASM 2 or 3. Run the circuit to see its gates and results. All calculations run locally in this browser.",
      "打开文件、选择示例或输入 OpenQASM 2 或 3 代码。运行电路即可查看量子门和模拟结果。所有计算都在本地浏览器中完成。",
      "ファイルを開くか、サンプルを選ぶか、OpenQASM 2 または 3 を入力します。実行するとゲートと結果が表示されます。計算はすべてこのブラウザー内で行われます。"],
    basisInfo: [
      "Enter the input state as an unsigned address. Use decimal, binary (0b101), hexadecimal (0x5) or octal (0o5). Qubit 0 is the rightmost bit.",
      "用无符号地址指定输入态。支持十进制、二进制（0b101）、十六进制（0x5）及八进制（0o5）。最右边的位对应第 0 个量子比特。",
      "入力状態には符号なしのアドレスを指定します。10 進数、2 進数（0b101）、16 進数（0x5）、8 進数（0o5）を使えます。量子ビット 0 が右端です。"],
    pairInfo: [
      "Bosonic Pair always evaluates amplitudes symbolically. Allow estimates uses Spinor’s fast search to choose candidate addresses. Turn it off to use the block’s own search. Either way, approximate sign interactions can cause large errors in phase and magnitude. Arch labels these amplitudes as estimates.",
      "Bosonic Pair 始终以符号方式计算振幅。开启“允许估算”后，会采用 Spinor 的快速搜索策略选择候选地址。关闭后则使用分块自身的搜索策略。无论哪种方式，符号相互作用的近似都可能导致相位和模长出现较大误差。这些振幅会标为估算值。",
      "Bosonic Pair は常に記号計算で振幅を求めます。「推定を許可」をオンにすると Spinor の高速検索で候補を選び、オフにするとブロック独自の方法で選びます。どちらでも符号間の相互作用の近似により位相や絶対値に大きな誤差が生じることがあります。その場合、振幅には推定と表示されます。"],
    spinorInfo: [
      "Matchgate routing keeps the original addresses and uses polynomial time and quadratic matrix storage. When the conversion needs a phase approximation, turn on Allow estimates. The resulting amplitudes and probabilities can have large errors. With routing off, Spinor can use dense tables that grow exponentially with cutwidth.",
      "匹配门路由保留原始地址，在多项式时间内计算。矩阵占用的内存随量子比特数的平方增长。若转换需要近似相位，请开启“允许估算”。估算的振幅和概率可能有较大误差。关闭路由时，Spinor 可使用大小随割宽呈指数增长的稠密表。",
      "マッチゲートルーティングは元のアドレスを保ったまま、多項式時間で計算します。行列のメモリ使用量は量子ビット数の二乗に比例します。位相の近似が必要な場合は「推定を許可」をオンにしてください。振幅や確率に大きな誤差が生じることがあります。ルーティングがオフの場合、Spinor はカット幅に応じて指数関数的に大きくなる表を使うことがあります。"],
    measureInfo: [
      "Use radians or multiples of π, such as ry(-pi/4). Put measurements at the end. Arch shows amplitudes before measurement.",
      "角度使用弧度或 π 的倍数，例如 ry(-pi/4)。测量须放在电路末尾。Arch 显示测量前的振幅。",
      "角度はラジアンまたは π の倍数で入力します（例 ry(-pi/4)）。測定は末尾に置いてください。Arch は測定前の振幅を表示します。"],
    circuitInfo: [
      "Logical shows the original gates. Routed shows the ring schedule, including inserted swaps. Arrows connect the ends of the ring. Point to a gate for details. Drag the overview to navigate long routes.",
      "逻辑视图显示原始量子门。路由后视图显示环形调度和插入的交换门。箭头表示环的首尾相连。将鼠标悬停在门上可查看详情。电路较长时，可拖动缩略图浏览。",
      "論理表示では元のゲート、配線後の表示では挿入されたスワップを含むリング上の配置が見られます。両端の矢印はリングの接続を示します。ゲートにポインターを合わせると詳細が表示されます。長い回路は全体図をドラッグして移動できます。"],
    candidateInfo: [
      "Arch shows up to 16 candidate addresses sorted by probability. Both searches can miss peaks. Select a row or bar to inspect an amplitude and its Walsh sum. Stopping a run keeps completed values.",
      "Arch 按概率降序显示最多 16 个候选地址。两种搜索方式都可能错过峰值。选择表格行或柱形可查看振幅及其 Walsh 和。停止运行会保留已计算的结果。",
      "候補アドレスを確率の高い順に最大 16 件表示します。どちらの検索でもピークを見逃す場合があります。行または棒を選択すると振幅と Walsh 和を確認できます。停止しても計算済みの値は残ります。"],
    plotInfo: [
      "Mint shows the real part and cyan the imaginary part. Magnitude shows |A|. Probability is |A|². Bars scale to the largest value shown. Copy or download results for full precision.",
      "薄荷绿表示实部，青色表示虚部。模长为 |A|，概率为 |A|²。条形长度按显示值中的最大值缩放。复制或下载结果可保留完整精度。",
      "ミント色が実部、シアンが虚部です。絶対値は |A|、確率は |A|² です。棒の長さは表示中の最大値に合わせています。コピーまたはダウンロードすると全桁の値を取得できます。"],
    factorInfo: [
      "Positions lists the first 16 Walsh factors in storage order. Polynomial shows the entire expression.",
      "位置视图按存储顺序列出前 16 个 Walsh 因子。多项式视图显示完整表达式。",
      "位置には格納順に先頭 16 件の Walsh 因子が、多項式には式全体が表示されます。"],
    readerInfo: [
      "Query up to 16 output addresses directly, even before running the circuit. The oracle and inspector use the same amplitude calculation as the simulator.",
      "运行电路前也可直接查询最多 16 个输出地址。振幅查询、地址检查和模拟器共用同一套振幅计算方法。",
      "回路を実行する前でも、出力アドレスを最大 16 件まで直接照会できます。オラクルと詳細表示はシミュレーターと同じ方法で振幅を計算します。"],
    queryInfo: [
      "Separate addresses with commas or spaces. Sorting keeps the original query index. Exact results include an algebraic expression. Numerical values are subject to rounding.",
      "请用逗号或空格分隔地址。排序后仍保留原始查询序号。精确结果包含代数表达式。数值结果可能存在舍入误差。",
      "アドレスをカンマまたは空白で区切ります。並べ替えても元の照会番号は保持されます。厳密解には代数式が付きます。数値には丸め誤差が生じることがあります。"],

    // Live results and simulator activity
    ready: ["Ready to run", "准备就绪", "実行準備完了"],
    building: ["Routing gates and building the polynomial…", "正在路由量子门并构建多项式…", "ゲートを配線し、多項式を構築中…"],
    preparing: ["Preparing the oracle…", "正在准备振幅查询…", "オラクルを準備中…"],
    reading: ["Reading amplitudes…", "正在计算振幅…", "振幅を計算中…"],
    completed: ["Simulation complete", "模拟完成", "シミュレーション完了"],
    countOne: ["1 candidate", "1 个候选地址", "候補 1 件"],
    countMany: ["{0} candidates", "{0} 个候选地址", "候補 {0} 件"],
    estOne: ["1 estimate", "1 个估算值", "推定 1 件"],
    estMany: ["{0} estimates", "{0} 个估算值", "推定 {0} 件"],
    stopped: ["Simulation stopped", "模拟已停止", "シミュレーションを停止しました"],
    someComplete: ["{0} of {1} amplitudes complete. Select a row to inspect it.", "已完成 {0}/{1} 个振幅。选择一行查看详情。", "振幅を {1} 件中 {0} 件計算しました。行を選ぶと詳細が表示されます。"],
    interrupted: ["Calculation interrupted. Completed results are still available.", "计算中断。仍可查看已完成的结果。", "計算が中断されました。計算済みの結果は引き続き確認できます。"],
    noFactors: ["This polynomial has no stored factors.", "此多项式没有存储的因子。", "この多項式には格納された因子がありません。"],
    finding: ["Finding candidate addresses…", "正在搜索候选地址…", "候補アドレスを検索中…"],
    buildingPoly: ["Building the polynomial…", "正在构建多项式…", "多項式を構築中…"],
    captionOrder: ["Results sort by probability when complete.", "计算完成后将按概率排序。", "完了すると確率順に並びます。"],
    captionTable: ["Select a row to inspect its amplitude.", "选择一行查看振幅详情。", "行を選ぶと振幅の詳細が表示されます。"],
    captionPlot: ["Select a bar to inspect its amplitude.", "选择柱形查看振幅详情。", "棒を選ぶと振幅の詳細が表示されます。"],
    captionFactors: ["The first 16 Walsh factors in storage order.", "按存储顺序显示前 16 个 Walsh 因子。", "格納順に先頭 16 件の Walsh 因子を表示します。"],
    outputSigns: ["Output signs", "输出符号", "出力符号"],
    hiddenSigns: ["Hidden signs", "隐藏符号", "隠れ符号"],
    fastExact: ["Fast candidate search · Exact block amplitudes", "快速候选搜索 · 精确分块振幅", "高速候補検索 · 厳密なブロック振幅"],
    blockExact: ["Block search · Exact block amplitudes", "分块搜索 · 精确分块振幅", "ブロック検索 · 厳密なブロック振幅"],
    corrected: ["All projected signs restored", "投影符号已全部恢复", "射影で失われた符号をすべて復元"],
    normWarn: ["Total probability was {0} before normalization. Amplitudes may be inaccurate.", "归一化前的总概率为 {0}。振幅可能不准确。", "正規化前の確率の合計は {0} です。振幅が不正確な可能性があります。"],
    spinorWarn: ["Spinor projection estimate. Phase and probability may be inaccurate.", "Spinor 投影估算。相位和概率可能不准确。", "Spinor 射影による推定です。位相と確率が不正確な可能性があります。"],
    pairWarn: ["Bosonic Pair estimate · {0} approximate sign interactions. Phase and magnitude may be far off.", "Bosonic Pair 估算 · {0} 处符号相互作用使用了近似。相位和模长可能存在较大误差。", "Bosonic Pair の推定 · 符号間の相互作用を {0} か所で近似しました。位相と絶対値に大きな誤差が生じる場合があります。"],
    omitted: ["Estimate · {0} of {1} residual rotations omitted", "估算 · 已省略 {1} 个残余旋转中的 {0} 个", "推定 · 残余回転 {1} 件のうち {0} 件を省略"],
    omittedWarn: ["Phase and probability may be inaccurate.", "相位和概率可能不准确。", "位相と確率が不正確な可能性があります。"],
    equation: ["Equation", "方程", "方程式"],
    viewSum: ["View sum", "查看求和式", "和を表示"],
    exactAmp: ["Exact amplitude", "精确振幅", "厳密な振幅"],
    exactProbability: ["Exact probability", "精确概率", "厳密な確率"],
    exact: ["Exact", "精确值", "厳密解"],
    pending: ["Pending", "待处理", "待機中"],
    basisMethod: ["Deterministic basis state", "确定性基态", "確定した基底状態"],
    pairCorrected: ["Bosonic Pair · corrected projection", "Bosonic Pair · 已校正投影", "Bosonic Pair · 補正済み射影"],
    pairExact: ["Bosonic Pair · exact blocks", "Bosonic Pair · 精确分块", "Bosonic Pair · 厳密なブロック計算"],
    pairEstimate: ["Bosonic Pair · symbolic estimate", "Bosonic Pair · 符号估算", "Bosonic Pair · 記号計算による推定"],
    spinorEstimate: ["Spinor projection estimate", "Spinor 投影估算", "Spinor 射影による推定"],
    routeExact: ["Matchgate routing · Exact conversion", "匹配门路由 · 精确转换", "マッチゲートルーティング · 厳密な変換"],
    routeEstimate: ["Matchgate routing estimate", "匹配门路由估算", "マッチゲートルーティングによる推定"],
    routeWarn: ["Matchgate routing · Phase approximations at {0} gates. Amplitudes and probabilities may have large errors.", "匹配门路由 · 在 {0} 个门上使用了相位近似。振幅和概率可能有较大误差。", "マッチゲートルーティング · {0} 個のゲートで位相を近似しました。振幅や確率に大きな誤差が生じることがあります。"],
    grover: ["Verified Grover circuit", "已验证的 Grover 电路", "検証済み Grover 回路"],
    amplification: ["Verified amplification", "已验证的振幅放大", "検証済み振幅増幅"],
    exactScalar: ["Exact scalar", "精确标量", "厳密なスカラー"],
    numerical: ["Direct numerical amplitude", "直接数值振幅", "振幅の直接数値計算"],
    pfaffian: ["Spinor Pfaffian", "Spinor Pfaffian", "Spinor パフィアン"],
    phase: ["Phase polynomial", "相位多项式", "位相多項式"],
    joint: ["Coherent sum", "相干求和", "コヒーレント和"],
    baked: ["Pauli-frame baking", "泡利标架预计算", "パウリフレームの事前計算"],
    weighted: ["Complex ratio", "复数比值", "複素比"],
    active: ["{0} active bits", "{0} 个活跃位", "アクティブなビット数 {0}"],
    retained: ["All {0} residual rotations retained", "保留全部 {0} 个残余旋转", "残余回転 {0} 件をすべて保持"],
    noSigns: ["No hidden signs", "没有隐藏符号", "隠れ符号なし"],
    ampDetail: ["Target {0} · {1} iterations · {2} workspace qubits restored", "目标 {0} · 迭代 {1} 次 · 已复原 {2} 个辅助量子比特", "対象 {0} · 反復 {1} 回 · 補助量子ビット {2} 個を復元"],
    groverDetail: ["{0} data qubits · {1} marked · {2} iterations · {3} workspace qubits restored", "{0} 个数据量子比特 · 标记 {1} 个 · 迭代 {2} 次 · 已复原 {3} 个辅助量子比特", "データ量子ビット {0} 個 · マーク {1} 件 · 反復 {2} 回 · 補助量子ビット {3} 個を復元"],
    ampCount: ["{0} amplitudes", "{0} 个振幅", "振幅 {0} 件"],
    resolving: ["Resolving amplitude…", "正在计算振幅…", "振幅を計算中…"],
    prepareCircuit: ["Preparing the circuit…", "正在准备电路…", "回路を準備中…"],
    addressCount: ["{0} / {1} addresses", "已完成 {0}/{1} 个地址", "アドレス {0} / {1} 件"],
    oracleDone: ["Query complete", "查询完成", "照会完了"],
    resume: ["Query to resume", "重新查询以继续", "再度照会して再開"],
    highest: ["Highest probability first", "按概率降序", "確率の高い順"],
    oracleInput: ["{0} qubits · Input {1}", "{0} 个量子比特 · 输入 {1}", "{0} 量子ビット · 入力 {1}"],
    byQuery: ["Use query order", "按查询顺序", "照会順に並べる"],
    byProbability: ["Sort by probability", "按概率排序", "確率順に並べる"],
    rowInterrupted: ["Interrupted", "已中断", "中断"],
    rowStopped: ["Stopped", "已停止", "停止"],
    evaluating: ["Evaluating…", "计算中…", "計算中…"],
    queued: ["Queued", "排队中", "順番待ち"],
    qubitCount: ["{0} qubits", "{0} 个量子比特", "{0} 量子ビット"],
    "Interference chain": ["Interference chain", "链式干涉", "連鎖干渉"],
    "Ring interference": ["Ring interference", "环形干涉", "リング干渉"],
    "Bell pair": ["Bell pair", "贝尔对", "ベル対"],
    "GHZ state": ["GHZ state", "GHZ 态", "GHZ 状態"],
    "Phase rotations": ["Phase rotations", "相位旋转", "位相回転"],
    "Three-wire gates": ["Three-wire gates", "三比特门", "3 量子ビットゲート"],
    "Mixed · seed 69": ["Mixed · seed 69", "混合电路 · 种子 69", "混合回路 · シード 69"],
    readError: ["Unable to read {0}. Check the file and its UTF-8 encoding.", "无法读取 {0}。请检查文件和 UTF-8 编码。", "{0} を読み込めません。ファイルと UTF-8 エンコーディングを確認してください。"],
    clipboardError: ["Clipboard unavailable. Download the result instead.", "剪贴板不可用，请下载结果。", "クリップボードを使えません。結果をダウンロードしてください。"],
    copied: ["Copied to clipboard", "已复制到剪贴板", "クリップボードにコピーしました"],
    countError: ["Enter 1 to 16 addresses.", "请输入 1 到 16 个地址。", "アドレスを 1～16 件入力してください。"],
    addressError: ["Enter an unsigned {0}-bit address.", "请输入 {0} 位无符号地址。", "{0} ビットの符号なしアドレスを入力してください。"],
    inputError: ["Enter an unsigned {0}-bit input state.", "请输入 {0} 位无符号输入态。", "入力状態には {0} ビットの符号なし整数を指定してください。"],
    literalError: ["Invalid address {0}. Use decimal, 0b, 0x or 0o.", "地址 {0} 无效。请使用十进制、0b、0x 或 0o。", "アドレス {0} が無効です。10 進数、0b、0x、0o を使用してください。"],
    error: ["{0}", "错误 · {0}", "エラー · {0}"],
  };

  // Keep the user's literal operands intact when displaying parser diagnostics.
  const diagnostics = [
    [/^Expected a final semicolon$/, "语句末尾缺少分号", "文末にセミコロンが必要です"],
    [/^Unknown operand (.+)$/, "未知操作数 {0}", "不明なオペランド {0}"],
    [/^Index out of bounds in (.+)$/, "{0} 中的索引越界", "{0} のインデックスが範囲外です"],
    [/^Invalid declaration (.+)$/, "无效的声明 {0}", "無効な宣言 {0}"],
    [/^Measurement size mismatch$/, "测量位数不匹配", "測定するビット数が一致しません"],
    [/^Only terminal measurements are supported$/, "仅支持电路末尾的测量", "測定は回路の末尾でのみ使用できます"],
    [/^Unsupported (?:instruction|gate|Oracle gate) (.+)$/, "不支持的指令 {0}", "未対応の命令 {0}"],
    [/^Missing or unexpected angle for (.+)$/, "{0} 的角度缺失或多余", "{0} の角度が不足しているか、不要な角度があります"],
    [/^Use radians or a multiple of pi, got (.+)$/, "请用弧度或 π 的倍数替换 {0}", "{0} はラジアンまたは π の倍数で指定してください"],
    [/^Incompatible operands in (.+)$/, "{0} 中的操作数不兼容", "{0} のオペランドに互換性がありません"],
    [/^Repeated wire in (.+)$/, "{0} 使用了重复的量子比特", "{0} で同じ量子ビットが重複しています"],
    [/^Expected at least one qubit$/, "至少需要一个量子比特", "量子ビットが 1 個以上必要です"],
    [/^Cannot normalize the projected Spinor state/, "无法归一化投影后的 Spinor 态。", "Spinor の射影状態を正規化できません。"],
    [/^This routing needs phase estimates/, "此路由需要估算相位。请开启“允许估算”再运行。", "この変換には位相の推定が必要です。「推定を許可」をオンにして実行してください。"],
    [/^Expected a nonnegative integer cutwidthBits/, "割宽必须为非负整数。", "カット幅には 0 以上の整数を入力してください。"],
    [/^Local worker failed to start/, "本地计算线程启动失败。", "ローカルワーカーを起動できませんでした。"],
    [/^Invalid array length/, "数组长度无效。", "配列の長さが無効です。"],
  ];

  const storageKey = "arch.language";
  const choice = document.getElementById("language");
  let current = 0;
  const format = (text, args) => text.replace(/\{(\d+)\}/g, (_, i) => args[i]);
  function t(key, ...args) {
    const entry = strings[key][current];
    return args.length ? format(entry, args) : entry;
  }

  function diagnostic(message) {
    const value = String(message);
    const bits = /^Expected an unsigned (\d+)-bit (input|address)/.exec(value);
    if (bits) return t(bits[2] + "Error", bits[1]);
    const literal = /^invalid literal for int\(\) with base 0: (.*)/.exec(value);
    if (literal) return t("literalError", literal[1]);
    if (current) {
      for (const item of diagnostics) {
        const m = item[0].exec(value);
        if (m) return format(item[current], m.slice(1));
      }
    }
    return t("error", value);
  }

  // Language changes update the existing page without replacing controls.
  function apply(language) {
    const code = Object.hasOwn(languages, language) ? language : "en";
    choice.value = code;
    current = languages[code];
    document.documentElement.lang = code === "zh" ? "zh-Hans" : code;
    for (const el of document.querySelectorAll("[data-t]")) el.textContent = t(el.dataset.t);
    for (const [key, attr] of [["tip", "title"], ["label", "aria-label"], ["placeholder", "placeholder"]]) {
      for (const el of document.querySelectorAll("[data-" + key + "]")) el.setAttribute(attr, t(el.dataset[key]));
    }
  }
  function init(refresh) {
    let saved;
    try { saved = localStorage.getItem(storageKey); } catch { /* Storage can be unavailable for local files. */ }
    apply(saved);
    choice.onchange = () => {
      apply(choice.value);
      try { localStorage.setItem(storageKey, choice.value); } catch { /* Per-tab language still works. */ }
      refresh();
    };
  }
  const english = (key, ...args) => format(strings[key][0], args);
  return {t, english, diagnostic, init};
})();
