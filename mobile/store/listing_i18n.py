"""App Store listing text for the locales STRUCTURA already uses (besides tr / en, which live in asc_metadata.py).
Key = language part of the App Store locale; LOCALES = the App Store locale codes to create."""

LOCALES = ["tr", "en-US", "de-DE", "fr-FR", "es-ES", "ru", "zh-Hans", "ja", "ar-SA"]

# Name to use when plain "HydroHub" is already taken in a locale by another developer.
FALLBACK_NAME = {
    "en": "HydroHub Fluid Mechanics",
    "tr": "HydroHub Akışkanlar Mekaniği",
    "de": "HydroHub Strömungsmechanik",
    "fr": "HydroHub Mécanique des fluides",
    "es": "HydroHub Mecánica de fluidos",
    "ru": "HydroHub Механика жидкости",
    "zh": "HydroHub 流体力学",
    "ja": "HydroHub 流体力学",
    "ar": "HydroHub ميكانيكا الموائع",
}

EXTRA = {
    "de": dict(
        subtitle="Strömungsmechanik-Rechner",
        promo="Rohrströmung, Pumpen, offene Gerinne, kompressible Strömung und mehr: ein Offline-Rechner, "
              "der jeden Lösungsschritt zeigt.",
        keywords="Strömungsmechanik,Hydraulik,Rohrhydraulik,Pumpe,Bernoulli,Reynolds,Gerinne,Turbine,Druckverlust",
        description="""HydroHub ist ein Ingenieur-Rechner für Strömungsmechanik und Hydraulik, der vollständig auf Ihrem Gerät läuft – ohne Internetverbindung. Für Studierende des Bau-, Maschinen- und Umweltingenieurwesens sowie für Ingenieure in der Praxis.

LÖSUNG SCHRITT FÜR SCHRITT
Jede Berechnung zeigt die allgemeine Formel, die eingesetzten Zahlen und das Ergebnis mit Einheit. Lassen Sie die Unbekannte leer: Die Rechenmaschine löst die Gleichung vorwärts oder rückwärts.

THEMEN
• Stoffeigenschaften, Viskosität, Oberflächenspannung
• Hydrostatik, Manometer, Kräfte auf getauchte Flächen, Auftrieb
• Bernoulli- und Energiegleichung, Impulssatz
• Dimensionsanalyse und Ähnlichkeit
• Rohrströmung: Darcy–Weisbach, Colebrook, örtliche Verluste, Rohrnetze
• Umströmung: Widerstand und Auftrieb, Grenzschicht
• Kompressible Strömung: Düsen, senkrechter und schräger Verdichtungsstoß
• Gerinneströmung: Manning, kritischer Abfluss, Wechselsprung
• Pumpen und Turbinen: Betriebspunkt, NPSH, Ähnlichkeitsgesetze

GEPRÜFTE RECHENKERNE
Die Rechenkerne wurden an 1832 Aufgaben eines Standard-Lehrbuchs der Strömungsmechanik geprüft: 1207 Rechenaufgaben wurden mit der Lösung des Buches oder einer unabhängigen Handrechnung verglichen, ohne Abweichung. Die Prüftabelle ist in der App einsehbar und als Excel exportierbar.

FUNKTIONEN
• SI- und US-Einheiten; Werte mit Einheit eingeben (z. B. 5 cm, 0.2 ft3/s)
• Universeller Gleichungslöser für eigene Gleichungen
• Grafik- und Schnellansicht
• 10 Sprachen, darunter Deutsch, Englisch, Türkisch, Französisch und Spanisch
• Alles läuft auf dem Gerät: kein Konto, keine Datenerhebung, keine Werbung""",
    ),
    "fr": dict(
        subtitle="Mécanique des fluides",
        promo="Écoulement en conduite, pompes, canaux, écoulement compressible et plus : un calculateur "
              "hors ligne qui détaille chaque étape.",
        keywords="hydraulique,fluide,conduite,pompe,Bernoulli,Reynolds,canal,turbine,débit,pression,Darcy,tuyère",
        description="""HydroHub est un calculateur d'ingénierie pour la mécanique des fluides et l'hydraulique qui fonctionne entièrement sur votre appareil, sans connexion Internet. Conçu pour les étudiants en génie civil, mécanique et environnement, et pour les ingénieurs en exercice.

SOLUTIONS PAS À PAS
Chaque calcul affiche la formule générale, les valeurs substituées et le résultat avec ses unités. Laissez l'inconnue vide : le moteur résout l'équation dans un sens ou dans l'autre.

THÈMES
• Propriétés des fluides, viscosité, tension superficielle
• Hydrostatique, manomètres, forces sur les surfaces immergées, poussée d'Archimède
• Équations de Bernoulli et de l'énergie, théorème de la quantité de mouvement
• Analyse dimensionnelle et similitude
• Écoulement en conduite : Darcy–Weisbach, Colebrook, pertes singulières, réseaux
• Écoulements externes : traînée et portance, couche limite
• Écoulement compressible : tuyères, chocs droits et obliques
• Écoulement à surface libre : Manning, régime critique, ressaut hydraulique
• Pompes et turbines : point de fonctionnement, NPSH, lois de similitude

MOTEURS VÉRIFIÉS
Les moteurs ont été testés sur 1832 éléments d'un manuel universitaire de référence en mécanique des fluides : 1207 problèmes numériques ont été comparés à la réponse du livre ou à un calcul manuel indépendant, sans aucun écart. Le tableau de vérification est consultable dans l'application et exportable vers Excel.

FONCTIONNALITÉS
• Unités SI et anglo-saxonnes ; saisissez les valeurs avec leur unité (ex. 5 cm, 0.2 ft3/s)
• Solveur d'équations universel pour vos propres équations
• Vues graphique et résultat rapide
• 10 langues, dont le français, l'anglais, l'allemand, l'espagnol et l'arabe
• Tout est calculé sur l'appareil : pas de compte, pas de collecte de données, pas de publicité""",
    ),
    "es": dict(
        subtitle="Mecánica de fluidos",
        promo="Flujo en tuberías, bombas, canales abiertos, flujo compresible y más: una calculadora sin "
              "conexión que muestra cada paso de la solución.",
        keywords="hidráulica,fluidos,tubería,bomba,Bernoulli,Reynolds,canal,turbina,caudal,presión,Darcy,tobera",
        description="""HydroHub es una calculadora de ingeniería para mecánica de fluidos e hidráulica que funciona por completo en su dispositivo, sin conexión a Internet. Pensada para estudiantes de ingeniería civil, mecánica y ambiental, y para ingenieros en ejercicio.

SOLUCIONES PASO A PASO
Cada cálculo muestra la fórmula general, los valores sustituidos y el resultado con sus unidades. Deje la incógnita en blanco: el motor resuelve la ecuación en sentido directo o inverso.

TEMAS
• Propiedades de los fluidos, viscosidad, tensión superficial
• Hidrostática, manómetros, fuerzas sobre superficies sumergidas, flotación
• Ecuaciones de Bernoulli y de la energía, ecuación de cantidad de movimiento
• Análisis dimensional y semejanza
• Flujo en tuberías: Darcy–Weisbach, Colebrook, pérdidas menores, redes
• Flujo externo: arrastre y sustentación, capa límite
• Flujo compresible: toberas, ondas de choque normales y oblicuas
• Flujo en canales abiertos: Manning, flujo crítico, resalto hidráulico
• Bombas y turbinas: punto de operación, NPSH, leyes de semejanza

MOTORES VERIFICADOS
Los motores se probaron con 1832 elementos de un libro de texto universitario estándar de mecánica de fluidos: 1207 problemas numéricos se compararon con la respuesta del libro o con un cálculo manual independiente, sin discrepancias. La tabla de verificación puede verse en la aplicación y exportarse a Excel.

FUNCIONES
• Unidades SI e inglesas; escriba los valores con su unidad (p. ej., 5 cm, 0.2 ft3/s)
• Solucionador universal de ecuaciones para sus propias ecuaciones
• Vistas de gráfico y de resultado rápido
• 10 idiomas, entre ellos español, inglés, francés, alemán y árabe
• Todo se calcula en el dispositivo: sin cuenta, sin recopilación de datos, sin anuncios""",
    ),
    "ru": dict(
        subtitle="Расчёты механики жидкости",
        promo="Течение в трубах, насосы, открытые каналы, сжимаемые течения и многое другое: офлайн-калькулятор, "
              "показывающий каждый шаг решения.",
        keywords="гидравлика,гидромеханика,труба,насос,Бернулли,Рейнольдс,канал,турбина,расход,давление,Дарси",
        description="""HydroHub — инженерный калькулятор по механике жидкости и газа и гидравлике, который работает полностью на устройстве, без подключения к интернету. Создан для студентов строительных, машиностроительных и экологических специальностей и практикующих инженеров.

РЕШЕНИЕ ПО ШАГАМ
Каждый расчёт показывает общую формулу, подстановку чисел и результат с единицами измерения. Оставьте неизвестную пустой — расчётное ядро решит уравнение в прямом или обратном направлении.

ТЕМЫ
• Свойства жидкостей, вязкость, поверхностное натяжение
• Гидростатика, манометры, силы давления на погружённые поверхности, плавучесть
• Уравнения Бернулли и энергии, уравнение количества движения
• Анализ размерностей и подобие
• Течение в трубах: Дарси–Вейсбах, Колбрук, местные потери, сети труб
• Внешнее обтекание: сопротивление и подъёмная сила, пограничный слой
• Сжимаемые течения: сопла, прямой и косой скачки уплотнения
• Течение в открытых каналах: Маннинг, критический режим, гидравлический прыжок
• Насосы и турбины: рабочая точка, NPSH, законы подобия

ПРОВЕРЕННЫЕ РАСЧЁТНЫЕ ЯДРА
Расчётные ядра проверены на 1832 пунктах стандартного вузовского учебника по механике жидкости: 1207 числовых задач сопоставлены с ответом учебника или с независимым ручным расчётом, расхождений нет. Таблица проверки доступна в приложении и выгружается в Excel.

ВОЗМОЖНОСТИ
• Единицы СИ и американские; вводите значения с единицами (напр. 5 cm, 0.2 ft3/s)
• Универсальный решатель для собственных уравнений
• Графики и быстрый просмотр результата
• 10 языков, включая русский, английский, немецкий, французский и китайский
• Все расчёты на устройстве: без регистрации, без сбора данных, без рекламы""",
    ),
    "zh": dict(
        subtitle="流体力学与水力学计算器",
        promo="管流、水泵、明渠流、可压缩流等：离线工程计算器，展示每一步求解过程。",
        keywords="流体力学,水力学,管道,水泵,伯努利,雷诺数,明渠,水轮机,流量,压力,沿程损失,喷管,工程计算",
        description="""HydroHub 是一款流体力学与水力学工程计算器，完全在设备上运行，无需联网。适用于土木、机械和环境工程专业的学生以及在职工程师。

分步求解
每个计算都会列出通用公式、代入数值后的算式以及带单位的结果。将未知量留空，计算引擎即可正向或反向求解方程。

涵盖内容
• 流体性质、黏度、表面张力
• 流体静力学、测压计、作用在淹没面上的力、浮力
• 伯努利方程与能量方程、动量方程
• 量纲分析与相似原理
• 管道流动：达西–魏斯巴赫公式、Colebrook 公式、局部损失、管网
• 外部绕流：阻力与升力、边界层
• 可压缩流动：喷管、正激波与斜激波
• 明渠流：曼宁公式、临界流、水跃
• 水泵与水轮机：工作点、NPSH、相似定律

经过验证的计算引擎
计算引擎已用一本标准本科流体力学教材中的 1832 个条目进行测试：1207 道数值题与教材答案或独立手算结果进行了比对，无一不符。验证表可在应用内查看，并可导出为 Excel。

功能
• 国际单位制与英制单位；输入数值时可带单位（如 5 cm、0.2 ft3/s）
• 通用方程求解器，可添加自定义方程
• 图表与快速结果视图
• 支持 10 种语言，包括中文、英语、日语、俄语和德语
• 全部计算在设备上完成：无需账户、不收集数据、无广告""",
    ),
    "ja": dict(
        subtitle="流体力学・水理学の計算ツール",
        promo="管路流れ、ポンプ、開水路、圧縮性流れなど。すべての解法ステップを表示するオフライン工学計算アプリ。",
        keywords="流体力学,水理学,管路,ポンプ,ベルヌーイ,レイノルズ数,開水路,タービン,流量,圧力,損失水頭,ノズル",
        description="""HydroHub は、流体力学と水理学の計算をインターネット接続なしで端末上だけで行う工学計算アプリです。土木・機械・環境工学の学生と実務技術者のために作られました。

ステップごとの解法
各計算で一般式、数値を代入した式、単位付きの結果を表示します。未知数を空欄にすれば、計算エンジンが方程式を順方向にも逆方向にも解きます。

対応分野
• 流体の性質、粘性、表面張力
• 静水力学、マノメーター、没水面に働く力、浮力
• ベルヌーイの式とエネルギー式、運動量の式
• 次元解析と相似則
• 管路の流れ：ダルシー・ワイスバッハ式、コールブルック式、局所損失、管網
• 外部流れ：抗力と揚力、境界層
• 圧縮性流れ：ノズル、垂直衝撃波と斜め衝撃波
• 開水路の流れ：マニング式、限界流、跳水
• ポンプと水車：運転点、NPSH、相似則

検証済みの計算エンジン
計算エンジンは、標準的な大学向け流体力学教科書の 1832 項目で検証しました。数値問題 1207 問を教科書の解答または独立した手計算と照合し、不一致はありません。検証表はアプリ内で確認でき、Excel に書き出せます。

機能
• SI 単位とヤード・ポンド法。値は単位付きで入力できます（例：5 cm、0.2 ft3/s）
• 独自の方程式を追加できる汎用方程式ソルバー
• グラフ表示とクイック結果表示
• 日本語、英語、中国語、ドイツ語、フランス語など 10 言語に対応
• 計算はすべて端末上で実行：アカウント不要、データ収集なし、広告なし""",
    ),
    "ar": dict(
        subtitle="حاسبة ميكانيكا الموائع",
        promo="الجريان في الأنابيب والمضخات والقنوات المفتوحة والجريان الانضغاطي وغيرها: حاسبة هندسية تعمل "
              "دون إنترنت وتعرض كل خطوة من الحل.",
        keywords="ميكانيكا الموائع,هيدروليك,أنابيب,مضخة,برنولي,رينولدز,قناة,توربين,تدفق,ضغط,دارسي",
        description="""HydroHub حاسبة هندسية لميكانيكا الموائع والهيدروليكا تعمل بالكامل على جهازك دون الحاجة إلى اتصال بالإنترنت. صُممت لطلاب الهندسة المدنية والميكانيكية والبيئية وللمهندسين الممارسين.

حل خطوة بخطوة
يعرض كل حساب الصيغة العامة، ثم التعويض بالأرقام، ثم النتيجة بوحداتها. اترك المجهول فارغًا وسيحل المحرك المعادلة في الاتجاه المباشر أو العكسي.

الموضوعات
• خواص الموائع، اللزوجة، التوتر السطحي
• الهيدروستاتيكا، المانومترات، القوى على الأسطح المغمورة، الطفو
• معادلة برنولي ومعادلة الطاقة، معادلة كمية الحركة
• التحليل البعدي والتشابه
• الجريان في الأنابيب: دارسي–فايسباخ، كولبروك، الفواقد الثانوية، شبكات الأنابيب
• الجريان الخارجي: السحب والرفع، الطبقة الحدية
• الجريان الانضغاطي: الفوهات، الصدمات العمودية والمائلة
• الجريان في القنوات المفتوحة: مانينغ، الجريان الحرج، القفزة الهيدروليكية
• المضخات والتوربينات: نقطة التشغيل، NPSH، قوانين التشابه

محركات حساب مُتحقق منها
اختُبرت المحركات على 1832 بندًا من كتاب جامعي قياسي في ميكانيكا الموائع: قورنت 1207 مسألة عددية بإجابة الكتاب أو بحساب يدوي مستقل، دون أي اختلاف. جدول التحقق متاح داخل التطبيق ويمكن تصديره إلى Excel.

المزايا
• وحدات SI والوحدات الأمريكية؛ اكتب القيم مع وحداتها (مثل 5 cm أو 0.2 ft3/s)
• حلّال معادلات عام يمكنك إضافة معادلاتك إليه
• عرض بياني وعرض سريع للنتائج
• 10 لغات منها العربية والفارسية والإنجليزية والتركية والفرنسية
• كل الحسابات تتم على الجهاز: لا حساب، لا جمع بيانات، لا إعلانات""",
    ),
}
